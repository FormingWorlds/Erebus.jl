# Distributed Computations via MPI

The MPI extension (`ErebusMPIExt`) and the GPU kernels (`ErebusCUDAExt`, `ErebusMetalExt`, `ErebusAMDGPUExt`) are experimental. They are exercised by their own tests and are not reachable from `simulation_loop`; results from them carry no correctness claim.

This guide explains how to configure and use distributed-memory primitives in `Erebus.jl` through the `MPI.jl` extension.

---

## Overview

Planetary thermal models at extreme spatial resolutions exceed the memory limit of a single compute node. To enable multi-node scaling, `Erebus.jl` provides 2D Cartesian domain decomposition and distributed memory primitives.

Key distributed components include:
- `DistributedGridTopology2D`: Maps subdomains to an MPI process grid via `MPI.Cart_create`.
- `HaloBuffer`: Stores pre-allocated buffers for non-blocking ghost cell exchange via `MPI.Isend` and `MPI.Irecv!`.
- `exchange_halos!`: Transports boundary data between adjacent subdomains in two dimensional steps.
- `DistributedStokesDarcyOperator`: Wraps local matrix-free operators and evaluates stencils at partition seams.
- `DistributedVector`: Stores partitioned degree-of-freedom vectors with global reductions (`distributed_dot`, `distributed_norm`).
- `migrate_markers!`: Transports marker particles that cross subdomain boundaries using `MPI.Alltoallv!`.

---

## Configuration Settings

The `[mpi]` configuration section controls parallel execution settings:

```toml
[grid]
xsize = 140000.0
ysize = 140000.0
Nx = 1024
Ny = 1024

[geometry]
spherical_flow = false

[solver]
experimental = true
hydromech_solver = "matrix_free"
darcy_elimination = true
preconditioner = "block_schur"
krylov_method = "fgmres"
krylov_rtol = 1.0e-6

[mpi]
enable = true
px = 2
py = 2
halo_width = 1
```

Parameters:
- `geometry.spherical_flow = false`: the matrix-free solver and `mpi.enable = true` both need the unweighted 2-D flow equations; configuration validation rejects them with the default `true`.
- `enable`: Activates distributed memory settings (default: `false`; requires `geometry.spherical_flow = false`).
- `px`: Number of subdomain partitions in the horizontal direction. Set to `0` for automatic factorization.
- `py`: Number of subdomain partitions in the vertical direction. Set to `0` for automatic factorization.
- `halo_width`: Width of the ghost cell layer (default: `1`).

---

## Using Distributed Primitives

Distributed functionality is provided via the `ErebusMPIExt` package extension, loaded automatically when `using MPI` is present in your environment.

### Setting Up a Distributed Topology

```julia
using MPI
using Erebus

MPI.Init()
comm = MPI.COMM_WORLD

# Create a 2D Cartesian topology over a 1024x1024 grid
topo = DistributedGridTopology2D(comm, 1024, 1024; px=2, py=2, halo_width=1)

println("Rank $(topo.rank): Local grid size $(topo.ny1_loc) x $(topo.nx1_loc)")
```

### Performing Halo Exchanges

Allocate a `HaloBuffer` and update ghost margins without memory allocations:

```julia
# Allocate field with halo margins
A = zeros(topo.ny1_loc + 2 * topo.halo_width, topo.nx1_loc + 2 * topo.halo_width)

# Pre-allocate communication buffers
buf = HaloBuffer{Float64}(1, size(A, 1), size(A, 2); halo_width=topo.halo_width)

# Exchange ghost cell values with cardinal and diagonal neighbors
exchange_halos!(topo, A; buffer=buf)
```

### Distributed Operator Evaluation

Use a local `MatrixFreeStokesDarcyOperator` named `local_op` and the topology `topo` for the same subdomain.
The input `local_x` is a flat Julia vector with 4 entries per node, including the halo nodes.
The operator exchanges halo values on a copy of the input.
Pass the local arrays to `mul!`.
A `DistributedVector` output does not support the kernel that evaluates the local product.

```julia
using LinearAlgebra

dist_op = DistributedStokesDarcyOperator(local_op, topo)
local_y = similar(local_x)
mul!(local_y, dist_op, local_x)

dims = (4, local_op.Ny1, local_op.Nx1)
X = reshape(local_x, dims)
Y = reshape(local_y, dims)
dot_val = distributed_dot(topo, X, Y)
norm_val = distributed_norm(topo, X)
```

The first index selects the field, the second the row and the third the column.
The reductions omit `topo.halo_width` rows and columns on each side, even at a physical boundary.
For a global sum, count each physical node on exactly one rank.
The array in the halo exchange example includes both endpoints of each local interval after you exclude the margins.
With that layout, the sum counts shared nodes more than once.
Check which rank owns each node before you compute a global residual.
Include nodes on the outer boundary in this check.
A reduction on a flat vector includes the halo entries.

### Migrating Marker Particles

When marker particles move across subdomain bounds, route them to their owning MPI rank:

```julia
# Markers coordinates and associated properties
xm = [10.0, 50000.0, 120000.0]
ym = [15.0, 60000.0, 130000.0]
material_type = [1, 2, 1]

# Migrate particles across ranks
migrated_out, migrated_in = migrate_markers!(topo, xm, ym, material_type)
```

---

## Current Status and Integration Roadmap

The distributed memory primitives in `ErebusMPIExt` implement domain decomposition, halo communication, distributed operator evaluation, and marker migration. Full multi-node orchestration of the top-level time integration loop (`simulation_loop`) for cluster nodes is under active development. Passing `cfg.mpi.enable = true` to `simulation_loop` throws an error: `"Distributed execution of simulation_loop is not available in this release."`
