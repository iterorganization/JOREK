"""Reduced Gears accuracy checks. Run with Python 3, independently of the element test."""
from math import exp, log, log2

LEVELS = (40, 80, 160, 320, 640)
# |G|^2 = a*t^2 + b*t + d for G=(0.2,0.12)+t*(0.35,-0.10)
a, b, d = 0.1325, 0.116, 0.0544


def solve(n, alternating, row, c, method):
    """Prescribe affine rho and fields. Start with one linearised Euler step."""
    x = 0.0 if row == "Up" else 1.0
    last = previous_h = 0.0
    for i in range(n):
        if alternating:
            h = (2, 4)[i % 2]/(3*n)
            t = (3*i - i % 2)/(3*n)
        else:
            h, t = 1/n, i/n
        r = h/previous_h if i else 0.0
        z = r/(1+r)
        dx = r*last
        if row == "Up":  # B=(t,0,1), rho=1 and UR=t
            correction = h*h if i and method == "full" else 0.0
            last = (z*dx - t*h - correction)/(1+z)
        else:
            rho = 1+t
            gg = gd = correction = 0.0
            if row == "V":
                gg, gd = (a*t+b)*t+d, (a*t+b/2)*h
            if i and method != "frozen":
                correction = (1+c)*h*dx
                if row == "V" and method == "full":
                    correction += (x*h+rho*dx)*gd + rho*x*a*h*h
            # Include the field derivative of the force and solve implicitly for x.
            loss = (1-c)*h
            rhs = rho*z*dx - c*x*h - rho*x*gd - loss*x*(1+gg+2*gd)
            last = (rhs-correction)/(rho*(1+z) + loss*(1+gg))
        x += last
        previous_h = h

    if row == "Up":
        return abs(x+0.5)
    if row == "V":
        integral = b-a/2 + (d-b+a)*log(2)
        return abs(x-0.5*exp(-(a+b)/2-(1-c)*integral))
    return abs(2*x-1) if row == "rho*T" else abs(x-0.5)


def front(n, corrected):
    """Prescribed rapid rise, same Euler start. Track pressure overshoot."""
    rho = temp = minimum = peak = 1.0
    dr = dx = 0.0
    for i in range(n):
        z = 0.5 if i else 0.0
        change = 1 + 3/(1+exp(-100*((i+1)/n-0.55))) - rho
        rhs = z*rho*dx - temp*((1+z)*change-z*dr)
        dx = (rhs - (2*dr*dx if corrected else 0))/(rho*(1+z))
        rho, dr, temp = rho+change, change, temp+dx
        minimum, peak = min(minimum, temp), max(peak, rho*temp)
    return minimum, peak-1


if __name__ == "__main__":
    cases = (("T", 1), ("rho*T", 1), ("W", 0), ("W", 1), ("V", 0), ("V", 1), ("Up", 0))
    for alternating in (False, True):
        print("Alternating" if alternating else "Uniform", "absolute error (order)", *LEVELS)
        for row, c in cases:
            methods = ("frozen", "density", "full") if row in ("V", "Up") else ("frozen", "full")
            for method in methods:
                errors = [solve(n, alternating, row, c, method) for n in LEVELS]
                orders = [log2(x/y) for x, y in zip(errors, errors[1:])]
                print(f"{row:5} {c} {method:7} {errors[0]:.5e}",
                      *(f"{x:.5e} ({p:.3f})" for x, p in zip(errors[1:], orders)))
                target = 2 if method == "full" else 1
                assert abs(orders[-1]-target) < 0.08, (row, c, method, orders)
    print("Front: N, (min T, peak pressure excess) frozen and corrected")
    for n in (10, 20, 40, 80, 160, 320, 640):
        print(n, front(n, False), front(n, True))
