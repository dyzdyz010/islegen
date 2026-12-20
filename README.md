# islegen

Procedural island generation with interactive egui visualization.

A faithful Rust implementation of [Procedural Island Generation (Part I)](https://brashandplucky.com/2025/09/07/procedural-island-generation-i.html) by Brash & Plucky.

## Features

- **Poisson Disk Sampling** (Bridson's algorithm) — blue noise seed point generation
- **Boundary Treatment** — interior, boundary, and exterior point rings
- **Delaunay Triangulation** — via `delaunator` crate
- **Voronoi Diagram** — using triangle centroids for smoother cells
- **Quad Mesh** — red-blue diamond pattern from Delaunay-Voronoi dual
- **Mountain Peak Seeds** — second Bridson pass with kd-tree nearest neighbor mapping

## Usage

```bash
cargo run --release
```

Use the left panel to switch between 5 visualization modes and adjust parameters (spacing `r`, peak spacing `R`, random seed).

## License

[MITNC-1.0](LICENSE)
