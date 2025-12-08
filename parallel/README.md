# Fixed-Mass Algorithm (FMA) Parallel Implementations

This workspace contains two high-performance variants of the Fixed-Mass Algorithm:

- `fma_hybrid_advanced.cpp`: Hybrid MPI + OpenMP version designed to leverage multiple nodes (MPI ranks) and multiple cores per node (threads).
- `fma_mpi.cpp`: Pure MPI implementation for environments where OpenMP is unavailable or undesired.

Both executables share the same command-line interface and dataset loaders.

## Prerequisites

1. **MPI toolchain**
   - Linux: OpenMPI or MPICH.
   - Windows: MS-MPI (install the runtime + SDK and use the Visual Studio Developer Command Prompt).
2. **C++17 compiler**
   - GCC ≥ 9, Clang ≥ 10, or MSVC ≥ 19.3.
3. **OpenMP support** (only for `fma_hybrid_advanced`): ensure your compiler flag enables OpenMP (e.g., `-fopenmp` or `/openmp`).
4. **Optional GDAL** (`-DUSE_GDAL`): enables direct sampling of GeoTIFF tiles (e.g., `wth_n60w120`). Install GDAL headers and libraries and expose them via `gdal-config` (Linux) or the appropriate `.lib` (Windows).

## Building

### Linux / WSL

```bash
# Hybrid MPI+OpenMP
mpicxx -O3 -std=c++17 -fopenmp fma_hybrid_advanced.cpp -o fma_hybrid

# Pure MPI
mpicxx -O3 -std=c++17 fma_mpi.cpp -o fma_mpi

# Optional GDAL support (adds GeoTIFF loader)
mpicxx -O3 -std=c++17 -fopenmp -DUSE_GDAL fma_hybrid_advanced.cpp -o fma_hybrid \
  $(gdal-config --cflags) $(gdal-config --libs)
mpicxx -O3 -std=c++17 -DUSE_GDAL fma_mpi.cpp -o fma_mpi \
  $(gdal-config --cflags) $(gdal-config --libs)
```

### Windows (MSVC + MS-MPI)

Run the commands inside the "x64 Native Tools for VS" prompt with MS-MPI on `PATH`, `INCLUDE`, and `LIB`:

```powershell
# Hybrid MPI+OpenMP
cl /O2 /std:c++17 /openmp fma_hybrid_advanced.cpp msmpi.lib /Fe:fma_hybrid.exe

# Pure MPI
cl /O2 /std:c++17 fma_mpi.cpp msmpi.lib /Fe:fma_mpi.exe

# With GDAL (adjust paths to your GDAL installation)
cl /O2 /std:c++17 /openmp /DUSE_GDAL fma_hybrid_advanced.cpp msmpi.lib gdal_i.lib /Fe:fma_hybrid.exe
cl /O2 /std:c++17 /DUSE_GDAL fma_mpi.cpp msmpi.lib gdal_i.lib /Fe:fma_mpi.exe
```

## Input options (shared)

Both executables accept the following flags:

| Flag                  | Description                                                                                   |
| --------------------- | --------------------------------------------------------------------------------------------- |
| `--input-file <path>` | Text/CSV file with `x y` columns (one point per line).                                        |
| `--input-dir <path>`  | Directory that contains multiple CSV/TSV/TXT/DAT files; all supported files are concatenated. |
| `--tif-dir <path>`    | Directory of GeoTIFF tiles (requires GDAL). Uses pixel centers as points.                     |
| `--max-points <N>`    | Limit the total number of points loaded (default: no cap).                                    |
| `--tif-stride <S>`    | Subsample every `S` pixels when reading GeoTIFFs (default: 64).                               |
| `--random <N>`        | Generate `N` uniform random points in `[0,1]^2`. Acts as a fallback if no dataset loads.      |
| `-h`, `--help`        | Print the option summary and exit.                                                            |

Auto-detection: if no inputs are specified, both programs look for a `wth_n60w120` directory in the current workspace (or `C:/Users/Aniketh/HPC_Project/wth_n60w120`) and attempt to sample its GeoTIFF tiles.

## Running the hybrid MPI+OpenMP binary

```bash
# 4 MPI ranks, automatic dataset detection (or fallback to random 10k points)
mpirun -np 4 ./fma_hybrid

# Explicit random dataset of 100k points
mpirun -np 4 ./fma_hybrid --random 100000

# GeoTIFF ingest with stride 128 and hard cap of 20k sampled points
mpirun -np 8 ./fma_hybrid --tif-dir ./wth_n60w120 --tif-stride 128 --max-points 20000
```

On systems with heterogeneous thread counts, control the OpenMP threads via `OMP_NUM_THREADS` (default: max hardware threads per rank).

## Running the pure MPI binary

```bash
# 4 MPI ranks, random dataset
mpirun -np 4 ./fma_mpi --random 50000


## Output
Both executables report, per `q` value:
```

q=<value> tau=<tau_q> Dq=<generalized_dimension>

```
followed by a summary table and the total wall-clock time (as measured by `MPI_Wtime`).

## Tips
- The algorithm is `O(N^2)` in the number of points. Use `--max-points` and, for GeoTIFFs, `--tif-stride` to keep runtimes reasonable.
- Ensure that all MPI ranks see the same dataset path (use absolute paths when running across multiple nodes).
- When GDAL is disabled, requesting `--tif-dir` will silently fall back to the random generator; enable `-DUSE_GDAL` to ingest the real tiles.
- For reproducible random inputs, edit the RNG seed inside each source file if needed.
```
