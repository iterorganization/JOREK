---
title: "Princeton StellarAI"
nav_order: 18
parent: "HPC & PC Configurations"
grand_parent: "Compilation and Libraries"
layout: default
render_with_liquid: false
---

# Running JOREK on the Princeton StellarAI Cluster

## Basic Information

**StellarAI** is a high-performance computing cluster managed by [Princeton Research Computing](https://researchcomputing.princeton.edu/systems/stellarai) serving Princeton University and Princeton Plasma Physics Laboratory (PPPL) researchers.

- **[StellarAI System Documentation](https://researchcomputing.princeton.edu/systems/stellarai)**
- **[Princeton Research Computing Slurm Guide](https://researchcomputing.princeton.edu/support/knowledge-base/slurm)**

**Compute nodes (`cpu` partition):**

- 96 CPU cores per node (2 × 48-core AMD EPYC 9475F Zen 5 processors)
- ~376 GB RAM per node (~361 GB schedulable)

> **StellarAI or Stellar?** StellarAI's AMD EPYC 9475F (Zen 5, 2024) processors are several generations newer than the Intel Cascade Lake (2019) processors of [Stellar](stellar.md). JOREK runs faster per time step on StellarAI, so it is usually the better choice. Use Stellar when a run needs more memory than a StellarAI node offers (~376 GB per StellarAI node, against ~760 GB per Stellar node and a 4 TB `bigmem` node), or when you want to keep using an existing Stellar build. Executables and solver libraries cannot be shared between the two clusters: build them separately on each.

### Accessing the Cluster

Connect via SSH using your Princeton NetID (requires campus network or Princeton/PPPL VPN and Duo two-factor authentication):

```bash
ssh -Y <netid>@stellarai-amd.princeton.edu
```

---

## Environment Setup

Add a helper function (or load the modules directly) in `~/.bashrc` to load a consistent Intel oneAPI + Intel MKL + Intel MPI + FFTW + HDF5 software stack:

```bash
start_jorek_stellarai() {
    module purge
    module load intel-oneapi/2026.0
    module load intel-mkl/2026.0
    module load intel-mpi/oneapi/2021.18
    module load hdf5/oneapi-2026.0/intel-mpi/1.14.6
    module load fftw/gcc/intel-mpi/3.3.11
}
```

The Intel Classic compilers (`icc`/`ifort`) used on Stellar are not available. Use `icx`/`ifx` and the `mpiicx`/`mpiicpx`/`mpiifx` wrappers.

---

## Building External Solver Libraries

You need to compile **SCOTCH 5.1.12b (`esmumps`)**, **MUMPS 5.8.1**, **ParMETIS 4.0.3** and **STRUMPACK 7.2.0** in a library directory `LIBDIR` after running `start_jorek_stellarai`. STRUMPACK is JOREK's default solver; **PaStiX 5.2.3** is an optional alternative. For general background on these dependencies, see [Compile](../compiling.md).

`icx` treats implicit function declarations, implicit `int` and missing `return` statements in old C code as errors, so SCOTCH 5.1.12b and PaStiX 5.2.3 need the `-Wno-implicit-function-declaration -Wno-implicit-int -Wno-return-type` flags shown below. The oneAPI MKL libraries are in `${MKLROOT}/lib`, not `${MKLROOT}/lib/intel64`.

### 1. SCOTCH 5.1.12b (`esmumps`)

Unpack `scotch_5.1.12_esmumps.tar.gz`, enter `src/`, and create `Makefile.inc`:

```makefile
EXE       =
LIB       = .a
OBJ       = .o

MAKE      = make
AR        = ar
ARFLAGS   = -ruv
CAT       = cat
CCS       = icx
CCP       = mpiicx
CCD       = mpiicx
CFLAGS    = -O3 -march=znver5 \
            -Wno-implicit-function-declaration -Wno-implicit-int -Wno-return-type \
            -DCOMMON_FILE_COMPRESS_GZ -DCOMMON_PTHREAD -DCOMMON_RANDOM_FIXED_SEED \
            -DSCOTCH_RENAME -DSCOTCH_RENAME_PARSER -DSCOTCH_PTHREAD \
            -DIDXSIZE32 -DINTSIZE32
CLIBFLAGS =
LDFLAGS   = -lz -lm -lrt -lpthread
CP        = cp
LEX       = flex -Pscotchyy -olex.yy.c
LN        = ln
MKDIR     = mkdir
MV        = mv
RANLIB    = ranlib
YACC      = bison -pscotchyy -y -b y
```

Compile SCOTCH, PT-SCOTCH, and `esmumps`:

```bash
make clean
make -j 8 scotch
make -j 8 ptscotch
make -j 8 esmumps
```

### 2. MUMPS 5.8.1

In the MUMPS directory, create `Makefile.inc`, setting `SCOTCHDIR` to your SCOTCH build:

```makefile
SCOTCHDIR   = /path/to/scotch_5.1.12_esmumps
ISCOTCH     = -I$(SCOTCHDIR)/include
LSCOTCH     = -L$(SCOTCHDIR)/lib -lesmumps -lscotch -lscotcherr

LPORDDIR    = $(topdir)/PORD/lib/
IPORD       = -I$(topdir)/PORD/include/
LPORD       = -L$(LPORDDIR) -lpord$(PLAT)

ORDERINGSF  = -Dpord -Dscotch
ORDERINGSC  = $(ORDERINGSF)
LORDERINGS  = $(LPORD) $(LSCOTCH)
IORDERINGSF = $(ISCOTCH)
IORDERINGSC = $(IPORD) $(ISCOTCH)

PLAT        =
LIBEXT      = .a
LIBEXT_SHARED = .so
SONAME      = -soname
SHARED_OPT  = -shared
FPIC_OPT    = -fPIC
OUTC        = -o 
OUTF        = -o 
RM          = /bin/rm -f
AR          = ar vr 
RANLIB      = ranlib

CC          = mpiicx
FC          = mpiifx
FL          = mpiifx

MKLLIB      = $(MKLROOT)/lib
LAPACK      = -L$(MKLLIB) -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core
SCALAP      = -L$(MKLLIB) -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64
LIBPAR      = $(SCALAP) $(LAPACK)
INCSEQ      = -I$(topdir)/libseq
LIBSEQ      = $(LAPACK) -L$(topdir)/libseq -lmpiseq$(PLAT)
LIBBLAS     = -L$(MKLLIB) -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core
LIBOTHERS   = -liomp5 -lpthread -lm -ldl
CDEFS       = -DAdd_

OPTF        = -O3 -march=znver5 -qopenmp -DGEMMT_AVAILABLE
OPTL        = -O3 -march=znver5 -qopenmp
OPTC        = -O3 -march=znver5 -qopenmp -Wno-implicit-function-declaration

INCS        = $(INCPAR)
LIBS        = $(LIBPAR)
LIBSEQNEEDED =
```

Then build:

```bash
make -j 8
```

### 3. STRUMPACK 7.2.0 (with ParMETIS 4.0.3)

JOREK asks STRUMPACK for ParMETIS ordering by default, so STRUMPACK must be built with ParMETIS.

First build ParMETIS 4.0.3 and the METIS 5.1.0 bundled with it (32-bit integers, the default) into `$LIBDIR/parmetis-4.0.3/install`:

```bash
curl -LO https://karypis.github.io/glaros/files/sw/parmetis/parmetis-4.0.3.tar.gz
tar xzf parmetis-4.0.3.tar.gz
cd parmetis-4.0.3/metis
make config cc=icx prefix=$LIBDIR/parmetis-4.0.3/install
make -j 8 && make install
cd ..
make config cc=mpiicx cxx=mpiicpx prefix=$LIBDIR/parmetis-4.0.3/install
make -j 8 && make install
```

Download [STRUMPACK 7.2.0](https://github.com/pghysels/STRUMPACK/releases/tag/v7.2.0) and build it with CMake, taking METIS and ParMETIS from the step above and BLAS, LAPACK and ScaLAPACK from MKL:

```bash
PM=$LIBDIR/parmetis-4.0.3/install
MKL="-L${MKLROOT}/lib -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl"
cd STRUMPACK-7.2.0
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=$PWD/install \
  -DCMAKE_C_COMPILER=mpiicx -DCMAKE_CXX_COMPILER=mpiicpx -DCMAKE_Fortran_COMPILER=mpiifx \
  -DCMAKE_CXX_FLAGS="-O3 -march=znver5" \
  -DSTRUMPACK_USE_CUDA=OFF -DSTRUMPACK_USE_HIP=OFF -DSTRUMPACK_USE_SYCL=OFF \
  -DTPL_ENABLE_SLATE=OFF -DTPL_ENABLE_MAGMA=OFF -DTPL_ENABLE_BPACK=OFF -DTPL_ENABLE_ZFP=OFF \
  -DTPL_ENABLE_SCOTCH=OFF -DTPL_ENABLE_PTSCOTCH=OFF -DTPL_ENABLE_PARMETIS=ON \
  -DTPL_METIS_INCLUDE_DIRS=$PM/include -DTPL_METIS_LIBRARIES=$PM/lib/libmetis.a \
  -DTPL_PARMETIS_INCLUDE_DIRS=$PM/include -DTPL_PARMETIS_LIBRARIES=$PM/lib/libparmetis.a \
  -DTPL_BLAS_LIBRARIES="$MKL" -DTPL_LAPACK_LIBRARIES="$MKL" \
  -DTPL_SCALAPACK_LIBRARIES="-L${MKLROOT}/lib -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 $MKL"
cmake --build build -j 8
cmake --install build
```

CMake should report `Found ParMETIS`, and `install/include/StrumpackConfig.h` should contain `#define STRUMPACK_USE_PARMETIS`. The library is installed in `install/lib64`.

### 4. PaStiX 5.2.3 (optional alternative to STRUMPACK)

Unpack `pastix_5.2.3`, enter `src/`, copy a template to `config.in`, and set the key StellarAI oneAPI + MKL + PT-SCOTCH options:

```makefile
HOSTARCH    = i686_pc_linux
VERSIONBIT  = _64bit
CCPROG      = icx -Wall -Wno-implicit-function-declaration -Wno-implicit-int -Wno-return-type
CFPROG      = ifx
CF90PROG    = ifx
MCFPROG     = mpiifx
MPCCPROG    = mpiicx -Wall -Wno-implicit-function-declaration -Wno-implicit-int -Wno-return-type
CF90CCPOPT  = -fpp
CCFOPT      = -O3 -march=znver5
EXTRALIB    = -lifcore -lm -lrt -lpthread

VERSIONMPI  = _mpi
VERSIONSMP  = _smp
VERSIONSCH  = _static
CCTYPES     = -DFORCE_INT32 -DINTSIZE32
VERSIONPRC  = _double
CCTYPESFLT  = -DFORCE_DOUBLE -DPREC_DOUBLE

CCPASTIX   := $(CCPASTIX) -DPASTIX_FUNNELED -DNO_MPI_TYPE -DMEMORY_USAGE -DSTATS_SOPALIN

SCOTCH_HOME = /path/to/scotch_5.1.12_esmumps
CCPASTIX   := $(CCPASTIX) -I$(SCOTCH_HOME)/include -DDISTRIBUTED -DWITH_SCOTCH
EXTRALIB   := $(EXTRALIB) -L$(SCOTCH_HOME)/lib -lscotch -lptscotch -lscotcherrexit

BLAS_HOME   = ${MKLROOT}/lib
BLASLIB     = -L$(BLAS_HOME) -lmkl_intel_lp64 -lmkl_sequential -lmkl_core
```

Then build and export PaStiX into `pastix_5.2.3/install`:

```bash
make clean
make -j 8 expor
```

---

## Compiling JOREK

1. Clone JOREK (see [Getting JOREK](../../get_jorek.md)) and activate the environment (`start_jorek_stellarai`).
2. Create `Makefile.inc` in the root of your JOREK repository, updating `LIBDIR` (and `MODEL`) for your directory layout:

```makefile
# --- Select physics model (e.g., model303, model333, model600)
MODEL             = model303

# --- Compiler settings (defaults.mk adds -r8 -fpp -qopenmp -align automatically)
COMPILER_FAMILY   = intel
FC                = mpiifx
CC                = mpiicx
CXX               = mpiicpx

FFLAGS           += -O2 -march=znver5 -i4
DEFINES          += -DFUNNELED

# --- Feature and solver switches
# Note: Do not enable USE_PASTIX and USE_STRUMPACK simultaneously
USE_PASTIX        = 0
USE_PASTIX_MURGE  = 0
USE_PASTIX6       = 0
USE_STRUMPACK     = 1
USE_MUMPS         = 1
USE_HIPS          = 0
USE_WSMP          = 0
USE_BLOCK         = 1
USE_FFTW          = 1
USE_HDF5          = 1

# --- Root directory containing external solver builds
LIBDIR            = /path/to/jorek_libs_stellarai

ifeq (1, $(USE_PASTIX))
  PASTIX_HOME      = $(LIBDIR)/pastix_5.2.3
  LIB_PASTIX       = `$(PASTIX_HOME)/install/pastix-conf --libs`
  LIB_PASTIX_MURGE = `$(PASTIX_HOME)/install/pastix-conf --libs_murge`
  LIB_PASTIX_BLAS  = `$(PASTIX_HOME)/install/pastix-conf --blas`
  INC_PASTIX       = `$(PASTIX_HOME)/install/pastix-conf --incs`
endif

ifeq (1, $(USE_MUMPS))
  MUMPS_HOME      = $(LIBDIR)/MUMPS_5.8.1
  SCOTCH_HOME     = $(LIBDIR)/scotch_5.1.12_esmumps
  LIB_SCOTCH      = -L$(SCOTCH_HOME)/lib -lesmumps -lscotch -lscotcherr
  MKLLIB          = -L${MKLROOT}/lib -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 \
                    -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread
  LIB_MUMPS       = -L$(MUMPS_HOME)/lib -lzmumps -ldmumps -lsmumps -lcmumps -lmumps_common \
                    $(LIB_SCOTCH) -L$(MUMPS_HOME)/PORD/lib -lpord $(MKLLIB)
  INC_MUMPS       = $(MUMPS_HOME)/include
  INC_MUMPS_EXTRA = -I$(SCOTCH_HOME)/include
  ORDLIB          = -L$(MUMPS_HOME)/PORD/lib -lpord
endif

ifeq (1, $(USE_STRUMPACK))
  STRUMPACK_HOME  = $(LIBDIR)/STRUMPACK-7.2.0/install
  PARMETIS_HOME   = $(LIBDIR)/parmetis-4.0.3/install
  MKLLIB          = -L${MKLROOT}/lib -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 \
                    -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl
  STRUMPACKINC    = -I$(STRUMPACK_HOME)/include -I$(PARMETIS_HOME)/include
  STRUMPACKLIB    = -L$(STRUMPACK_HOME)/lib64 -lstrumpack -L$(PARMETIS_HOME)/lib -lparmetis -lmetis $(MKLLIB)
  DEFINES        += -DNEWSPK         # STRUMPACK >= 7: reuse the matrix structure between solves
endif

# --- FFTW Library (provided by fftw/gcc/intel-mpi/3.3.11)
LIBFFTW           = $(FFTW_PATH)/lib64/libfftw3.a
INC_FFTW          = -I$(FFTW_PATH)/include

# --- Parallel HDF5 Library (provided by hdf5/oneapi-2026.0/intel-mpi/1.14.6)
HDF5_ROOT         = /usr/local/hdf5/oneapi-2026.0/intel-mpi/1.14.6
HDF5INCLUDE       = $(HDF5_ROOT)/include
HDF5LIB           = -L$(HDF5_ROOT)/lib64 -lhdf5hl_fortran -lhdf5_hl -lhdf5_fortran -lhdf5 -lz

# --- DIERCKX Library (only needed for eqdsk2jorek)
LIBDIERCKX        = $(LIBDIR)/libdierckx/libdierckx.a
```

   To use PaStiX instead, set `USE_PASTIX = 1` and `USE_STRUMPACK = 0`, and also set `use_pastix = .true.` and `use_strumpack = .false.` in the input namelist. The namelist defaults select STRUMPACK, so a PaStiX-only build stops at startup with `FATAL : use_strumpack/use_strumpack_eq/use_strumpack_prj requires defined USE_STRUMPACK` unless the namelist is changed.

3. Configure compile-time toroidal harmonic parameters (`n_tor`, `n_period`, `n_plane`) in `models/mod_settings.f90` (see [Hard-coded Parameters](../hard-coded_parameters.md)), then compile the main executable and post-processing tools:

```bash
make -j 8                        # Builds jorek_model<MODEL_NUMBER>
make -j 8 jorek2vtk jorek2_postproc
```

---

## Submitting Jobs with Slurm

### Partitions and QOS

You normally do not need to set `--partition` or `--qos`: StellarAI's job submission filter assigns both. `--time` is required, jobs longer than 24 hours are rejected, and `--mem=0` is not allowed (request memory explicitly, up to ~350G per node). A `--mail-user` address containing `netid`, `username` or `<` is also rejected as a placeholder.

All CPU jobs go to the `cpu` partition (95 nodes with 96 Zen 5 cores and ~376 GB RAM each). There is no separate debug, sub-node or large-memory partition.

The QOS is set by the requested walltime. Longer tiers have lower priority:

| QOS | Walltime | Priority | Running jobs per user | Queued jobs per user |
|---|---|---|---|---|
| `test` | ≤ 30 min | 6000 | 2 | 5 |
| `short` | ≤ 4 h | 4500 | 10 | 10 |
| `medium` | ≤ 24 h | 3500 | 10 | 10 |

Jobs beyond these limits stay queued with a reason such as `QOSMaxJobsPerUserLimit`. The limits change from time to time; check the current values with:

```bash
sacctmgr -nP show qos format=name,priority,maxjobspu,maxsubmitpu,maxwall | grep -E '^(test|short|medium)\|'
```

### Example Slurm Job Script (`jobscript`)

Two environment variables are particularly important on StellarAI's GPFS filesystem:

- `export HDF5_USE_FILE_LOCKING=FALSE`: Prevents HDF5 file-locking errors on shared GPFS storage.
- `export FORT_BUFFERED=true`: Enables Intel Fortran buffered I/O so ASCII grid/diagnostic files write in milliseconds rather than minutes on GPFS.

Let Slurm place the MPI tasks with `srun --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores`, and do not set `I_MPI_PIN_DOMAIN=auto`. With Intel MPI's `auto` domains, two tasks are pinned to the same 48 cores (for 4 tasks × 24 threads, tasks 0 and 1 shared cores 0–47, and tasks 2 and 3 shared cores 48–95), which made PaStiX about 2× slower and STRUMPACK more than 50× slower.

The MKL and memory settings are specific to the AMD processors: `MKL_ENABLE_INSTRUCTIONS=AVX512` makes MKL use its AVX-512 kernels, and `MKL_DISABLE_FAST_MM`, `MALLOC_TRIM_THRESHOLD_`, `MALLOC_MMAP_THRESHOLD_` and `FI_MR_CACHE_MONITOR` stop memory use growing by ~14 GB at every PaStiX refactorization.

```bash
#!/bin/bash
#SBATCH --job-name=jorek_run
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4       # 4 MPI tasks x 24 OpenMP threads = 96 cores (1 full node)
#SBATCH --cpus-per-task=24
#SBATCH --mem=350G                # Up to ~361G available per node; --mem=0 is rejected
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
##SBATCH --mail-type=FAIL
##SBATCH --mail-user=             # Your real address (placeholders are rejected)

# --- Load build-matching modules ---
module purge
module load intel-oneapi/2026.0
module load intel-mkl/2026.0
module load intel-mpi/oneapi/2021.18
module load hdf5/oneapi-2026.0/intel-mpi/1.14.6
module load fftw/gcc/intel-mpi/3.3.11

# --- GPFS I/O settings ---
export HDF5_USE_FILE_LOCKING=FALSE
export FORT_BUFFERED=true

# --- MKL and memory settings ---
export MKL_ENABLE_INSTRUCTIONS=AVX512
export MKL_DISABLE_FAST_MM=1
export MALLOC_TRIM_THRESHOLD_=0
export MALLOC_MMAP_THRESHOLD_=131072
export FI_MR_CACHE_MONITOR=disabled

# --- OpenMP threads (task placement is done by srun below) ---
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_STACKSIZE=512M
export OMP_PROC_BIND=close
export OMP_PLACES=cores

echo "Starting JOREK on $(hostname) with $SLURM_NTASKS MPI tasks x $OMP_NUM_THREADS OpenMP threads"

srun --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores ./jorek_model303 < input_jorek | tee jorek_${SLURM_JOB_ID}.log
```
