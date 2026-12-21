#!/usr/bin/env python3
"""List, show and compare the namelist history stored in JOREK HDF5 restart files.

Every HDF5 restart file contains the namelist &in1 of the run segment that wrote it and of all
earlier run segments (see communication/mod_nml_history.f90):

    /namelist/<NNNNNN>/in1    namelist text of the run segment that started at time step NNNNNN
    /namelist/<NNNNNN>/date   date and time at which that run segment was started

The file namelist.h5 in the run directory has the same layout and contains the run segments
started in that directory; all commands work on it as well.

A segment is selected as FILE[:STEP]. STEP may be any time step index; the segment that was
active at that step is used (default: the last segment in the file).

Examples:
    jorek_nml_history.py list jorek001000.h5
    jorek_nml_history.py show jorek001000.h5:450 -o input_450.nml    # input for a rerun
    jorek_nml_history.py diff jorek001000.h5                         # last two segments
    jorek_nml_history.py diff jorek001000.h5:0 jorek001000.h5:450
    jorek_nml_history.py diff run1/jorek000500.h5 run2/jorek000500.h5  # two different runs
    jorek_nml_history.py compare namelist.h5               # what changed at each restart
    jorek_nml_history.py compare namelist.h5 --table       # changed parameters x all segments
    jorek_nml_history.py compare namelist.h5 -p 'ETA*' -p TSTEP   # follow some parameters
    jorek_nml_history.py compare namelist.h5 --all --csv all_params.csv
    jorek_nml_history.py check jorek001000.h5:450 my_input    # segment vs. an input file

The text is the namelist as written by the Fortran compiler directly after the input was read, so
it contains all parameters including default values and can be used directly as input file.
"""

import argparse
import csv
import difflib
import fnmatch
import re
import sys

try:
    import h5py
except ImportError:
    sys.exit("ERROR: this script needs the Python package h5py")


class Segment:
    def __init__(self, index, date, text):
        self.index = index
        self.date = date
        self.text = text
        self._params = None

    @property
    def params(self):
        if self._params is None:
            self._params = parse_namelist(self.text)
        return self._params


def _read_string(dataset):
    """Return the string stored in a (scalar or one-element) HDF5 string dataset."""
    value = dataset[()]
    if hasattr(value, "shape") and value.shape:
        value = value.flat[0]
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    return str(value).rstrip("\x00")


def read_segments(path):
    """Return the list of run segments in the restart file, sorted by start index."""
    segments, unreadable = [], []
    with h5py.File(path, "r") as f:
        if "namelist" not in f:
            return segments, unreadable
        for name, group in f["namelist"].items():
            try:
                index = int(name)
            except ValueError:
                continue
            if not isinstance(group, h5py.Group) or "in1" not in group:
                unreadable.append(name)  # e.g. written by the former C tool nml2h5
                continue
            date = _read_string(group["date"]) if "date" in group else "unknown"
            segments.append(Segment(index, date, _read_string(group["in1"])))
    segments.sort(key=lambda s: s.index)
    return segments, unreadable


_NAME = re.compile(r"^\s*([A-Za-z][\w%()]*(?:\s*\([^)]*\))?)\s*=(.*)$")


def parse_namelist(text):
    """Split namelist text into {PARAMETER: value text}.

    Only meant for comparing namelists written by the same compiler: values are kept as
    whitespace-normalised text, continuation lines are appended to the preceding parameter.
    """
    params, name = {}, None
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("&") or stripped == "/":
            continue
        match = _NAME.match(line)
        if match:
            name = re.sub(r"\s+", "", match.group(1)).upper()
            params[name] = match.group(2)
        elif name is not None:
            params[name] += " " + stripped
    return {k: " ".join(v.split()).rstrip(",").rstrip() for k, v in params.items()}


def select(spec):
    """Parse FILE[:STEP] and return (file, segments, selected segment)."""
    path, step = spec, None
    if ":" in spec:
        head, tail = spec.rsplit(":", 1)
        if tail.isdigit():
            path, step = head, int(tail)
    segments, unreadable = read_segments(path)
    if unreadable:
        print(f"WARNING: {path}: segment(s) {', '.join(unreadable)} have an unknown format "
              "and are ignored", file=sys.stderr)
    if not segments:
        sys.exit(f"ERROR: {path} contains no namelist history")
    if step is None:
        return path, segments, segments[-1]
    active = [s for s in segments if s.index <= step]
    if not active:
        sys.exit(f"ERROR: {path} has no run segment that was active at step {step}")
    return path, segments, active[-1]


def cmd_list(args):
    for path in args.files:
        segments, unreadable = read_segments(path)
        print(f"{path}:")
        if not segments and not unreadable:
            print("  no namelist history")
        previous = None
        for seg in segments:
            if previous is None:
                note = f"{len(seg.params)} parameters"
            else:
                changed = sum(1 for k in set(seg.params) | set(previous.params)
                              if seg.params.get(k) != previous.params.get(k))
                note = f"{changed} parameter(s) changed"
            print(f"  segment from step {seg.index:6d}   started {seg.date}   {note}")
            previous = seg
        for name in unreadable:
            print(f"  segment {name}: unknown format (ignored)")


def cmd_show(args):
    _, _, seg = select(args.segment)
    if args.output:
        with open(args.output, "w") as f:
            f.write(seg.text)
        print(f"written namelist of the segment from step {seg.index} to {args.output}")
    else:
        sys.stdout.write(seg.text)


def cmd_diff(args):
    if args.other is None:
        # compare the selected segment of one file with the segment before it
        path, segments, b = select(args.segment)
        position = segments.index(b)
        if position == 0:
            sys.exit(f"ERROR: {path}: the segment from step {b.index} has no predecessor")
        a, path_a, path_b = segments[position - 1], path, path
    else:
        path_a, _, a = select(args.segment)
        path_b, _, b = select(args.other)
    label_a = f"{path_a}:{a.index}"
    label_b = f"{path_b}:{b.index}"

    if args.text:
        sys.stdout.writelines(difflib.unified_diff(
            a.text.splitlines(keepends=True), b.text.splitlines(keepends=True),
            fromfile=label_a, tofile=label_b))
        return

    print(f"--- {label_a}  (started {a.date})")
    print(f"+++ {label_b}  (started {b.date})")
    names = sorted(set(a.params) | set(b.params))
    changes = [n for n in names if a.params.get(n) != b.params.get(n)]
    for name in changes:
        old = a.params.get(name, "(not present)")
        new = b.params.get(name, "(not present)")
        print(f"{name}:\n    - {old}\n    + {new}")
    if not changes:
        print("no differences")


NOT_PRESENT = "(not present)"


def _value(segment, name):
    return segment.params.get(name, NOT_PRESENT)


def _shorten(text, width):
    """Cut text to at most width characters (width <= 0: no limit)."""
    if width <= 0 or len(text) <= width:
        return text
    return text[:max(width - 3, 1)] + "..."


def cmd_compare(args):
    segments, unreadable = read_segments(args.file)
    if unreadable:
        print(f"WARNING: {args.file}: segment(s) {', '.join(unreadable)} have an unknown format "
              "and are ignored", file=sys.stderr)
    if not segments:
        sys.exit(f"ERROR: {args.file} contains no namelist history")

    names = sorted(set().union(*(s.params for s in segments)))
    if args.param:
        patterns = [p.upper() for p in args.param]
        names = [n for n in names if any(fnmatch.fnmatchcase(n, p) for p in patterns)]
        if not names:
            sys.exit(f"ERROR: no parameter matches {' '.join(args.param)}")
    varying = [n for n in names if len({_value(s, n) for s in segments}) > 1]
    # Selected parameters are always shown, otherwise only those that change
    shown = names if (args.param or args.all) else varying

    if args.csv:
        with open(args.csv, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["parameter"] + [f"step {s.index}" for s in segments])
            writer.writerow(["(started)"] + [s.date for s in segments])
            for name in shown:
                writer.writerow([name] + [_value(s, name) for s in segments])
        print(f"written {len(shown)} parameter(s) x {len(segments)} run segment(s) to {args.csv}")
        return

    print(f"{args.file}: {len(segments)} run segment(s), "
          f"{len(varying)} parameter(s) changed at least once")
    if args.table:
        _print_table(segments, shown, 24 if args.width is None else args.width)
    else:
        _print_changelog(segments, shown, bool(args.param or args.all),
                         0 if args.width is None else args.width)


def _print_changelog(segments, names, show_initial, width):
    """For each restart, print the parameters that changed with respect to the previous segment."""
    first = segments[0]
    print(f"\nstep {first.index:>7}   started {first.date}   (first run segment)")
    if show_initial:
        for name in names:
            print(f"    {name} = {_shorten(_value(first, name), width)}")
    for previous, segment in zip(segments, segments[1:]):
        changes = [n for n in names if _value(previous, n) != _value(segment, n)]
        summary = f"{len(changes)} change(s)" if changes else "no changes"
        print(f"\nstep {segment.index:>7}   started {segment.date}   {summary}")
        for name in changes:
            print(f"    {name}: {_shorten(_value(previous, name), width)}"
                  f"  ->  {_shorten(_value(segment, name), width)}")


def _print_table(segments, names, width):
    """Print a table with one row per parameter and one column per run segment."""
    if not names:
        print("no parameter changed")
        return
    header = ["parameter"] + [f"step {s.index}" for s in segments]
    rows = [[name] + [_shorten(_value(s, name), width) for s in segments] for name in names]
    widths = [max(len(row[i]) for row in [header] + rows) for i in range(len(header))]
    for row in [header, ["-" * w for w in widths]] + rows:
        print("  ".join(cell.ljust(w) for cell, w in zip(row, widths)).rstrip())


def _mask_quotes(text):
    """Return text with the contents of quoted strings replaced by '#' (same length)."""
    out, quote = [], None
    for i, c in enumerate(text):
        if quote:
            out.append(c if c == quote else "#")
            if c == quote and not (i + 1 < len(text) and text[i + 1] == quote):
                quote = None
        else:
            out.append(c)
            if c in "'\"":
                quote = c
    return "".join(out)


def _strip_comments(text):
    """Remove Fortran comments (! outside of quoted strings) from every line."""
    lines = []
    for line in text.splitlines():
        position = _mask_quotes(line).find("!")
        lines.append(line if position < 0 else line[:position])
    return "\n".join(lines)


_ASSIGNMENT = re.compile(
    r"(?:^|(?<=[\s,]))([A-Za-z]\w*(?:\s*\([^()=]*\))?(?:\s*%\s*[A-Za-z]\w*(?:\s*\([^()=]*\))?)*)"
    r"\s*=(?!=)")


def read_input_group(path, group="in1"):
    """Return {PARAMETER: value text} of the namelist group in a hand-written input file."""
    with open(path) as f:
        text = _strip_comments(f.read())
    masked = _mask_quotes(text)
    start = re.search(r"[&$]" + group + r"\b", masked, re.IGNORECASE)
    if not start:
        sys.exit(f"ERROR: {path} contains no namelist group &{group}")
    end = re.search(r"/|[&$]end\b", masked[start.end():], re.IGNORECASE)
    stop = start.end() + end.start() if end else len(text)
    body, masked_body = text[start.end():stop], masked[start.end():stop]

    matches = list(_ASSIGNMENT.finditer(masked_body))
    params = {}
    for match, following in zip(matches, matches[1:] + [None]):
        name = re.sub(r"\s+", "", match.group(1)).upper()
        value_end = following.start() if following else len(body)
        params[name] = " ".join(body[match.end():value_end].split()).rstrip(",").rstrip()
    return params


def _convert(token):
    """Convert one namelist value to a comparable Python value."""
    if token[0] in "'\"":
        quote = token[0]
        inner = token[1:-1] if len(token) > 1 and token.endswith(quote) else token[1:]
        return ("string", inner.replace(quote * 2, quote).rstrip())
    if token.startswith("("):
        parts = [_convert(p.strip()) for p in token.strip("()").split(",")]
        return ("complex", tuple(p[1] for p in parts))
    number = re.sub(r"_\w+$", "", token).upper().replace("D", "E")
    try:
        return ("number", float(number))
    except ValueError:
        pass
    logical = token.upper().lstrip(".")
    if logical[:1] in ("T", "F"):
        return ("logical", logical[0] == "T")
    return ("other", token)


def parse_values(text):
    """Split a namelist value list into values; repeat counts r*v are expanded, null values
    (r* or empty entries between commas) are returned as None."""
    items, current, i = [], "", 0
    while i < len(text):
        c = text[i]
        if c in "'\"":                                  # quoted string, '' or "" escapes the quote
            j = i + 1
            while j < len(text):
                if text[j] == c:
                    if j + 1 < len(text) and text[j + 1] == c:
                        j += 2
                        continue
                    break
                j += 1
            current += text[i:j + 1]
            i = j + 1
        elif c == "(":                                  # complex number
            j = text.find(")", i)
            j = len(text) - 1 if j < 0 else j
            current += text[i:j + 1]
            i = j + 1
        elif c == "," or c.isspace():
            if current:
                items.append(current)
                current = ""
            if c == ",":
                items.append(",")
            i += 1
        else:
            current += c
            i += 1
    if current:
        items.append(current)

    values, expect_value = [], True
    for item in items:
        if item == ",":
            if expect_value:
                values.append(None)                     # null value
            expect_value = True
            continue
        repeat = re.match(r"^(\d+)\*(.*)$", item, re.S)
        if repeat:
            count, rest = int(repeat.group(1)), repeat.group(2)
            values.extend([_convert(rest) if rest else None] * count)
        else:
            values.append(_convert(item))
        expect_value = False
    return values


def _same(a, b, rtol):
    if a[0] == "number" and b[0] == "number":
        x, y = a[1], b[1]
        return x == y or abs(x - y) <= rtol * max(abs(x), abs(y))
    if a[0] == "complex" and b[0] == "complex" and len(a[1]) == len(b[1]):
        return all(x == y or abs(x - y) <= rtol * max(abs(x), abs(y)) for x, y in zip(a[1], b[1]))
    return a == b


def _subscript(name):
    """Split NAME(i), NAME(i:j) into (NAME, first, last); returns None for other subscripts."""
    match = re.match(r"^(.*)\(([^()]*)\)$", name)
    if not match:
        return None
    first, _, last = match.group(2).partition(":")
    try:
        first = int(first) if first else 1
        last = int(last) if last else None
    except ValueError:
        return None                                     # e.g. several dimensions
    if ":" not in match.group(2):
        last = first
    return match.group(1), first, last


def compare_with_stored(name, input_text, stored_params, rtol):
    """Compare one input file entry with the stored namelist.
    Returns (status, detail, stored text) with status 'same', 'different' or 'unknown'."""
    if name in stored_params:
        stored_text, first, last = stored_params[name], 1, None
    else:
        sub = _subscript(name)
        if sub is None or sub[0] not in stored_params:
            return "unknown", "not in the stored namelist", ""
        base, first, last = sub
        stored_text = stored_params[base]

    given = parse_values(input_text)
    if last is not None:
        given = given[:last - first + 1]
    stored = parse_values(stored_text)
    for k, value in enumerate(given):
        if value is None:
            continue                                    # null value: not set by the input file
        position = first - 1 + k
        if position >= len(stored):
            return "different", f"only {len(stored)} value(s) stored", stored_text
        if not _same(value, stored[position], rtol):
            detail = f"element {position + 1} differs" if len(stored) > 1 else ""
            return "different", detail, stored_text
    return "same", "", stored_text


def cmd_check(args):
    path, _, segment = select(args.segment)
    given = read_input_group(args.input)
    if not given:
        sys.exit(f"ERROR: {args.input}: &in1 contains no parameters")

    results = [(name, text) + compare_with_stored(name, text, segment.params, args.rtol)
               for name, text in given.items()]
    different = [r for r in results if r[2] == "different"]
    unknown = [r for r in results if r[2] == "unknown"]
    same = [r for r in results if r[2] == "same"]

    print(f"Comparing the {len(given)} parameter(s) set in {args.input} with the run segment "
          f"from step {segment.index} in {path} (started {segment.date})")
    width = args.width
    if different:
        print(f"\nDifferent ({len(different)}):")
        for name, text, _, detail, stored in different:
            note = f"   ({detail})" if detail else ""
            print(f"    {name}{note}\n        input:  {_shorten(text, width)}"
                  f"\n        stored: {_shorten(stored, width)}")
    if unknown:
        print(f"\nNot in the stored namelist ({len(unknown)}):  " + ", ".join(r[0] for r in unknown))
    if args.all and same:
        print(f"\nSame ({len(same)}):")
        for name, text, _, _, _ in same:
            print(f"    {name} = {_shorten(text, width)}")
    print(f"\n{len(same)} same, {len(different)} different, {len(unknown)} not in the stored namelist")
    if different or unknown:
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("list", help="list the run segments stored in restart files")
    p.add_argument("files", nargs="+", metavar="FILE")
    p.set_defaults(func=cmd_list)

    p = sub.add_parser("show", help="print (or write) the namelist of one run segment")
    p.add_argument("segment", metavar="FILE[:STEP]")
    p.add_argument("-o", "--output", help="write the namelist to this file instead of stdout")
    p.set_defaults(func=cmd_show)

    p = sub.add_parser("diff", help="show the parameters that differ between two run segments")
    p.add_argument("segment", metavar="FILE[:STEP]")
    p.add_argument("other", nargs="?", metavar="FILE[:STEP]",
                   help="segment to compare with (default: the segment before the first one)")
    p.add_argument("--text", action="store_true", help="plain unified diff of the namelist text")
    p.set_defaults(func=cmd_diff)

    p = sub.add_parser("compare", help="compare the namelists of all run segments in a file",
                       description="Compare the namelists of all run segments stored in a "
                       "restart file or in namelist.h5. By default only the parameters that "
                       "change at least once are shown, as a list of changes per restart.")
    p.add_argument("file", metavar="FILE")
    p.add_argument("-p", "--param", action="append", metavar="PATTERN",
                   help="only these parameters, shown even if they never change; wildcards "
                        "like 'ETA*' are allowed, case-insensitive (can be repeated)")
    p.add_argument("--all", action="store_true", help="show all parameters, also unchanged ones")
    p.add_argument("--table", action="store_true",
                   help="table with one row per parameter and one column per run segment")
    p.add_argument("--csv", metavar="OUT", help="write the table with full values to a CSV file")
    p.add_argument("--width", type=int, metavar="N",
                   help="cut values to N characters (default: 24 in tables, no limit otherwise; "
                        "0 = no limit)")
    p.set_defaults(func=cmd_compare)

    p = sub.add_parser("check", help="compare a run segment with a namelist input file",
                       description="Compare the run segment FILE[:STEP] with a namelist input "
                       "file. Only the parameters set in the &in1 group of the input file are "
                       "compared, by value (e.g. 1.d-6 equals 1.0000000000000001E-006, .true. "
                       "equals T). Exit code 1 if any parameter differs or is unknown.")
    p.add_argument("segment", metavar="FILE[:STEP]")
    p.add_argument("input", metavar="INPUT", help="namelist input file")
    p.add_argument("--all", action="store_true", help="also list the parameters that are the same")
    p.add_argument("--rtol", type=float, default=1e-12,
                   help="relative tolerance for real numbers (default: 1e-12)")
    p.add_argument("--width", type=int, default=100, metavar="N",
                   help="cut values to N characters (default: 100, 0 = no limit)")
    p.set_defaults(func=cmd_check)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
