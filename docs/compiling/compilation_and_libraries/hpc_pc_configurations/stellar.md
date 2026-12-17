---
title: "Princeton Stellar"
nav_order: 17
parent: "HPC & PC Configurations"
grand_parent: "Compilation and Libraries"
layout: default
render_with_liquid: false
---

# Running JOREK on the Princeton Stellar Cluster

## Basic Information

**Stellar** is a high-performance computing cluster managed by [Princeton Research Computing](https://researchcomputing.princeton.edu/systems/stellar) serving Princeton University and Princeton Plasma Physics Laboratory (PPPL) researchers.

- **[Stellar System Documentation](https://researchcomputing.princeton.edu/systems/stellar)**
- **[Princeton Research Computing Slurm Guide](https://researchcomputing.princeton.edu/support/knowledge-base/slurm)**

**Compute nodes (`pu` and `pppl` partitions):**

- 96 CPU cores per node (4 × 24-core 2.9 GHz Intel Xeon Platinum 8268 Cascade Lake processors)
- ~760 GB RAM per standard compute node (4 TB RAM on `bigmem`)
- HDR-100 (100 Gb/s) InfiniBand interconnect

> **Stellar or StellarAI?** Princeton Research Computing also runs [StellarAI](stellarai.md), whose CPU nodes have AMD EPYC 9475F (Zen 5, 2024) processors, several generations newer than Stellar's Intel Cascade Lake (2019). JOREK runs faster per time step on StellarAI, so it is usually the better choice. Use Stellar when a run needs more memory than a StellarAI node offers (~760 GB per Stellar node and a 4 TB `bigmem` node, against ~376 GB per StellarAI node), or when you want to keep using an existing Stellar build. Executables and solver libraries cannot be shared between the two clusters: build them separately on each.

### Accessing the Cluster

Connect via SSH using your Princeton NetID (requires campus network or Princeton/PPPL VPN and Duo two-factor authentication):

```bash
ssh -Y <netid>@stellar.princeton.edu
```

---

## Environment Setup

Add a helper function (or load the modules directly) in `~/.bashrc` to load a consistent Intel Classic + Intel MKL + Intel MPI + FFTW + HDF5 software stack:

```bash
start_jorek() {
    module purge
    module load intel/19.1
    module load intel-mkl/2020.1
    module load intel-mpi/intel/2021.1.1
    module load fftw/intel-19.1/3.3.9
    module load hdf5/intel-19.1/intel-mpi/1.10.6
}
```

---

## Building External Solver Libraries

You need to compile **SCOTCH 5.1.12b (`esmumps`)**, **MUMPS 5.8.1**, **ParMETIS 4.0.3** and **STRUMPACK 7.2.0** in a library directory `LIBDIR` after running `start_jorek`. STRUMPACK is JOREK's default solver; **PaStiX 5.2.3** is an optional alternative. For general background on these dependencies, see [Compile](../compiling.md).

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
CCS       = icc
CCP       = mpicc
CCD       = mpicc
CFLAGS    = -O3 -DCOMMON_FILE_COMPRESS_GZ -DCOMMON_PTHREAD -DCOMMON_RANDOM_FIXED_SEED \
            -DSCOTCH_RENAME -DSCOTCH_RENAME_PARSER -DSCOTCH_PTHREAD -restrict \
            -DIDXSIZE32 -DINTSIZE32
CLIBFLAGS =
LDFLAGS   = -g -lz -lm -lrt -I${I_MPI_ROOT}/intel64/include -lpthread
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

CC          = mpiicc
FC          = mpiifort
FL          = mpiifort

MKLLIB      = $(MKLROOT)/lib/intel64
LAPACK      = -L$(MKLLIB) -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core
SCALAP      = -L$(MKLLIB) -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64
LIBPAR      = $(SCALAP) $(LAPACK)
INCSEQ      = -I$(topdir)/libseq
LIBSEQ      = $(LAPACK) -L$(topdir)/libseq -lmpiseq$(PLAT)
LIBBLAS     = -L$(MKLLIB) -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core
LIBOTHERS   = -lpthread
CDEFS       = -DAdd_

OPTF        = -O -nofor_main -qopenmp -DGEMMT_AVAILABLE
OPTL        = -O -nofor_main -qopenmp
OPTC        = -O -qopenmp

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
make config cc=icc prefix=$LIBDIR/parmetis-4.0.3/install
make -j 8 && make install
cd ..
make config cc=mpiicc cxx=mpiicpc prefix=$LIBDIR/parmetis-4.0.3/install
make -j 8 && make install
```

Download [STRUMPACK 7.2.0](https://github.com/pghysels/STRUMPACK/releases/tag/v7.2.0) and build it with CMake, taking METIS and ParMETIS from the step above and BLAS, LAPACK and ScaLAPACK from MKL:

```bash
PM=$LIBDIR/parmetis-4.0.3/install
MKL="-L${MKLROOT}/lib/intel64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl"
cd STRUMPACK-7.2.0
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=$PWD/install \
  -DCMAKE_C_COMPILER=mpiicc -DCMAKE_CXX_COMPILER=mpiicpc -DCMAKE_Fortran_COMPILER=mpiifort \
  -DCMAKE_CXX_FLAGS="-O3 -xHost" \
  -DSTRUMPACK_USE_CUDA=OFF -DSTRUMPACK_USE_HIP=OFF -DSTRUMPACK_USE_SYCL=OFF \
  -DTPL_ENABLE_SLATE=OFF -DTPL_ENABLE_MAGMA=OFF -DTPL_ENABLE_BPACK=OFF -DTPL_ENABLE_ZFP=OFF \
  -DTPL_ENABLE_SCOTCH=OFF -DTPL_ENABLE_PTSCOTCH=OFF -DTPL_ENABLE_PARMETIS=ON \
  -DTPL_METIS_INCLUDE_DIRS=$PM/include -DTPL_METIS_LIBRARIES=$PM/lib/libmetis.a \
  -DTPL_PARMETIS_INCLUDE_DIRS=$PM/include -DTPL_PARMETIS_LIBRARIES=$PM/lib/libparmetis.a \
  -DTPL_BLAS_LIBRARIES="$MKL" -DTPL_LAPACK_LIBRARIES="$MKL" \
  -DTPL_SCALAPACK_LIBRARIES="-L${MKLROOT}/lib/intel64 -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 $MKL"
cmake --build build -j 8
cmake --install build
```

CMake should report `Found ParMETIS`, and `install/include/StrumpackConfig.h` should contain `#define STRUMPACK_USE_PARMETIS`. The library is installed in `install/lib64`.

### 4. PaStiX 5.2.3 (optional alternative to STRUMPACK)

Unpack `pastix_5.2.3`, enter `src/`, copy a template to `config.in`, and set the key Stellar Intel + MKL + PT-SCOTCH options:

```makefile
HOSTARCH    = i686_pc_linux
VERSIONBIT  = _64bit
CCPROG      = icc -Wall
CFPROG      = ifort
CF90PROG    = ifort
MCFPROG     = mpif90 -f90=ifort
MPCCPROG    = mpicc -cc=icc -Wall
CF90CCPOPT  = -fpp
CCFOPT      = -O3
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

BLAS_HOME   = ${MKLROOT}/lib/intel64
BLASLIB     = -L$(BLAS_HOME) -lmkl_intel_lp64 -lmkl_sequential -lmkl_core
```

Then build and export PaStiX into `pastix_5.2.3/install`:

```bash
make clean
make -j 8 expor
```

---

## Compiling JOREK

1. Clone JOREK (see [Getting JOREK](../../get_jorek.md)) and activate the environment (`start_jorek`).
2. Create `Makefile.inc` in the root of your JOREK repository, updating `LIBDIR` (and `MODEL`) for your directory layout:

```makefile
# --- Select physics model (e.g., model303, model333, model600)
MODEL             = model303

# --- Compiler settings (defaults.mk adds -r8 -fpp -qopenmp -align automatically)
COMPILER_FAMILY   = intel
FC                = mpiifort -mt_mpi
CC                = mpiicc   -mt_mpi
CXX               = mpiicpc  -mt_mpi

FFLAGS           += -O2 -xHost -i4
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
LIBDIR            = /path/to/jorek_libs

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
  MKLLIB          = -L${MKLROOT}/lib/intel64 -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 \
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
  MKLLIB          = -L${MKLROOT}/lib/intel64 -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 \
                    -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl
  STRUMPACKINC    = -I$(STRUMPACK_HOME)/include -I$(PARMETIS_HOME)/include
  STRUMPACKLIB    = -L$(STRUMPACK_HOME)/lib64 -lstrumpack -L$(PARMETIS_HOME)/lib -lparmetis -lmetis $(MKLLIB)
  DEFINES        += -DNEWSPK         # STRUMPACK >= 7: reuse the matrix structure between solves
endif

# --- FFTW Library (provided by fftw/intel-19.1/3.3.9)
LIBFFTW           = $(FFTW_PATH)/lib/libfftw3.a
INC_FFTW          = -I$(FFTW_PATH)/include

# --- Parallel HDF5 Library (provided by hdf5/intel-19.1/intel-mpi/1.10.6)
HDF5_ROOT         = /usr/local/hdf5/intel-19.1/intel-mpi/1.10.6
HDF5INCLUDE       = $(HDF5_ROOT)/include
HDF5LIB           = -L$(HDF5_ROOT)/lib64 -lhdf5hl_fortran -lhdf5_hl -lhdf5_fortran -lhdf5 -lz -lsz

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

You normally do not need to set `--partition` or `--qos`: Stellar's job submission filter assigns both. `--time` is required, jobs longer than 7 days are rejected, and `--mem=0` is not allowed (request memory explicitly, up to ~750G per node).

The partition is chosen as follows:

- Walltime ≤ 30 min → `all` partition (any Intel node) with the `stellar-debug` QOS. These jobs start fastest.
- Otherwise, PPPL accounts go to the `pppl` partition and all other users to the `pu` partition. Both have 96-core Cascade Lake nodes with ~760 GB RAM.
- A single-node job with fewer than 48 cores (less than half a node) and walltime > 30 min goes to the `serial` partition instead, keeping its `pu-` or `pppl-` QOS.
- `bigmem` (one 128-core, 4 TB node) is used only when requested with `--partition=bigmem`.

The QOS is set by the requested walltime. Longer tiers have lower priority and allow fewer running jobs per user:

| QOS | Walltime | Priority | Running jobs per user | Queued jobs per user | CPUs per user |
|---|---|---|---|---|---|
| `stellar-debug` | ≤ 30 min | 8000 | 2 | 10 | 4416 |
| `pu-short-stellar` | ≤ 24 h | 3000 | 8 | 12 | 5000 |
| `pu-medium-stellar` | ≤ 48 h | 1000 | 4 | 5 | 3000 |
| `pu-long-stellar` | ≤ 7 days | 0 | 3 | – | 2500 |
| `pppl-short-stellar` | ≤ 24 h | 3000 | 20 | – | 4096 |
| `pppl-medium-stellar` | ≤ 48 h | 1000 | 4 | – | 2048 |
| `pppl-long-stellar` | ≤ 7 days | 0 | 3 | – | 2048 |

Jobs beyond these limits stay queued with a reason such as `QOSMaxJobsPerUserLimit`. The limits change from time to time; check the current values with:

```bash
sacctmgr -nP show qos format=name,priority,maxjobspu,maxsubmitpu,maxtrespu | grep stellar
```

### Example Slurm Job Script (`jobscript`)

Two environment variables are particularly important on Stellar's GPFS filesystem:

- `export HDF5_USE_FILE_LOCKING=FALSE`: Prevents HDF5 file-locking errors on shared GPFS storage.
- `export FORT_BUFFERED=true`: Enables Intel Fortran buffered I/O so ASCII grid/diagnostic files write in milliseconds rather than minutes on GPFS.

Let Slurm place the MPI tasks with `srun --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores`, and do not set `I_MPI_PIN_DOMAIN=auto`. With Intel MPI's `auto` domains, several tasks are pinned to the same cores (for 6 tasks × 7 threads, all 42 threads ran on 14 cores), which makes PaStiX about 3–4× slower and can stall STRUMPACK in the factorization.

```bash
#!/bin/bash
#SBATCH --job-name=jorek_run
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16      # 16 MPI tasks x 6 OpenMP threads = 96 cores (1 full node)
#SBATCH --cpus-per-task=6
#SBATCH --mem=640G                # Up to ~750G available per standard 96-core node
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
##SBATCH --mail-type=FAIL
##SBATCH --mail-user=<netid>@princeton.edu

# --- Load build-matching modules ---
module purge
module load intel/19.1
module load intel-mkl/2020.1
module load intel-mpi/intel/2021.1.1
module load fftw/intel-19.1/3.3.9
module load hdf5/intel-19.1/intel-mpi/1.10.6

# --- GPFS I/O settings ---
export HDF5_USE_FILE_LOCKING=FALSE
export FORT_BUFFERED=true

# --- OpenMP threads (task placement is done by srun below) ---
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_STACKSIZE=512M
export OMP_PROC_BIND=close
export OMP_PLACES=cores

echo "Starting JOREK on $(hostname) with $SLURM_NTASKS MPI tasks x $OMP_NUM_THREADS OpenMP threads"

srun --cpus-per-task=$SLURM_CPUS_PER_TASK --cpu-bind=cores ./jorek_model303 < input_jorek | tee jorek_${SLURM_JOB_ID}.log
```
