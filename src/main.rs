use eframe::egui;
use rand::prelude::*;
use std::collections::HashMap;

// ============================================================
// Procedural Island Generation (Part I)
// Based on: https://brashandplucky.com/2025/09/07/procedural-island-generation-i.html
// ============================================================

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size([1200.0, 900.0]),
        ..Default::default()
    };
    eframe::run_native(
        "Procedural Island Generation",
        options,
        Box::new(|_cc| Ok(Box::new(App::new()))),
    )
}

// ---- Data structures ----

#[derive(Clone, Copy, Debug)]
struct Point {
    x: f64,
    y: f64,
}

impl Point {
    fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
    fn dist(&self, other: &Point) -> f64 {
        ((self.x - other.x).powi(2) + (self.y - other.y).powi(2)).sqrt()
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum PointKind {
    Interior,
    Boundary,
    Exterior,
}

#[derive(Clone)]
struct MeshData {
    points: Vec<Point>,
    point_kinds: Vec<PointKind>,
    triangles: Vec<[usize; 3]>,       // Delaunay triangles (indices into points)
    voronoi_vertices: Vec<Point>,      // One per triangle (centroid)
    voronoi_edges: Vec<[usize; 2]>,    // Edges between voronoi vertices (triangle indices)
    quads: Vec<[usize; 4]>,           // red-blue-red-blue quads
    peak_indices: Vec<usize>,          // Mountain peak seed points
}

// ---- Bridson's Poisson Disk Sampling ----

fn bridson_poisson_disk(r: f64, domain_min: f64, domain_max: f64, k: usize, rng: &mut impl Rng) -> Vec<Point> {
    let cell_size = r / std::f64::consts::SQRT_2;
    let grid_w = ((domain_max - domain_min) / cell_size).ceil() as usize + 1;
    let grid_h = grid_w;
    let mut grid: Vec<Option<usize>> = vec![None; grid_w * grid_h];
    let mut points: Vec<Point> = Vec::new();
    let mut active: Vec<usize> = Vec::new();

    let to_grid = |p: &Point| -> (usize, usize) {
        let gx = ((p.x - domain_min) / cell_size).floor() as usize;
        let gy = ((p.y - domain_min) / cell_size).floor() as usize;
        (gx.min(grid_w - 1), gy.min(grid_h - 1))
    };

    // Initial point
    let x0 = rng.random_range(domain_min..domain_max);
    let y0 = rng.random_range(domain_min..domain_max);
    let p0 = Point::new(x0, y0);
    let (gx, gy) = to_grid(&p0);
    grid[gy * grid_w + gx] = Some(0);
    points.push(p0);
    active.push(0);

    while !active.is_empty() {
        let idx = rng.random_range(0..active.len());
        let pi = active[idx];
        let parent = points[pi];
        let mut found = false;

        for _ in 0..k {
            let angle: f64 = rng.random_range(0.0..std::f64::consts::TAU);
            let dist: f64 = rng.random_range(r..(2.0 * r));
            let candidate = Point::new(parent.x + dist * angle.cos(), parent.y + dist * angle.sin());

            if candidate.x < domain_min || candidate.x >= domain_max
                || candidate.y < domain_min || candidate.y >= domain_max
            {
                continue;
            }

            let (cx, cy) = to_grid(&candidate);
            let mut too_close = false;

            let search_r = 2i32;
            for dy in -search_r..=search_r {
                for dx in -search_r..=search_r {
                    let nx = cx as i32 + dx;
                    let ny = cy as i32 + dy;
                    if nx < 0 || ny < 0 || nx >= grid_w as i32 || ny >= grid_h as i32 {
                        continue;
                    }
                    if let Some(ni) = grid[ny as usize * grid_w + nx as usize] {
                        if candidate.dist(&points[ni]) < r {
                            too_close = true;
                            break;
                        }
                    }
                }
                if too_close { break; }
            }

            if !too_close {
                let new_idx = points.len();
                grid[cy * grid_w + cx] = Some(new_idx);
                points.push(candidate);
                active.push(new_idx);
                found = true;
            }
        }

        if !found {
            active.swap_remove(idx);
        }
    }

    points
}

// ---- Boundary rings ----

fn generate_boundary_ring(n: usize, offset: f64) -> Vec<Point> {
    let mut pts = Vec::new();
    // Generate points along the 4 edges of the unit square, offset inward or outward
    let min = 0.0 - offset;
    let max = 1.0 + offset;
    let side_n = n / 4;
    let step = (max - min) / side_n as f64;

    // Top edge
    for i in 0..side_n {
        pts.push(Point::new(min + i as f64 * step, min));
    }
    // Right edge
    for i in 0..side_n {
        pts.push(Point::new(max, min + i as f64 * step));
    }
    // Bottom edge
    for i in 0..side_n {
        pts.push(Point::new(max - i as f64 * step, max));
    }
    // Left edge
    for i in 0..side_n {
        pts.push(Point::new(min, max - i as f64 * step));
    }

    pts
}

// ---- Build mesh ----

fn build_mesh(r: f64, peak_r: f64, seed: u64) -> MeshData {
    let mut rng = StdRng::seed_from_u64(seed);

    // 1) Poisson disk sampling in shrunk domain
    let margin = r;
    let interior_pts = bridson_poisson_disk(r, margin, 1.0 - margin, 30, &mut rng);
    let n_interior = interior_pts.len();

    // 2) Boundary rings
    let n_boundary = (4.0 / r).ceil() as usize;
    let boundary_pts = generate_boundary_ring(n_boundary, 0.0);
    let n_boundary_count = boundary_pts.len();
    let exterior_pts = generate_boundary_ring(n_boundary, r);
    let n_exterior_count = exterior_pts.len();

    // Combine all points
    let mut all_points: Vec<Point> = Vec::new();
    let mut point_kinds: Vec<PointKind> = Vec::new();

    for p in &interior_pts {
        all_points.push(*p);
        point_kinds.push(PointKind::Interior);
    }
    for p in &boundary_pts {
        all_points.push(*p);
        point_kinds.push(PointKind::Boundary);
    }
    for p in &exterior_pts {
        all_points.push(*p);
        point_kinds.push(PointKind::Exterior);
    }

    // 3) Delaunay triangulation
    let coords: Vec<delaunator::Point> = all_points
        .iter()
        .map(|p| delaunator::Point { x: p.x, y: p.y })
        .collect();

    let result = delaunator::triangulate(&coords);

    let mut triangles: Vec<[usize; 3]> = Vec::new();
    for i in (0..result.triangles.len()).step_by(3) {
        triangles.push([result.triangles[i], result.triangles[i + 1], result.triangles[i + 2]]);
    }

    // 4) Voronoi vertices = triangle centroids
    let voronoi_vertices: Vec<Point> = triangles
        .iter()
        .map(|tri| {
            let a = &all_points[tri[0]];
            let b = &all_points[tri[1]];
            let c = &all_points[tri[2]];
            Point::new(
                (a.x + b.x + c.x) / 3.0,
                (a.y + b.y + c.y) / 3.0,
            )
        })
        .collect();

    // 5) Build Voronoi edges (from half-edge adjacency)
    // Two triangles sharing an edge -> their centroids form a Voronoi edge
    let mut voronoi_edges: Vec<[usize; 2]> = Vec::new();
    let halfedges = &result.halfedges;
    let mut seen_edges = std::collections::HashSet::new();

    for e in 0..halfedges.len() {
        let opp = halfedges[e];
        if opp == delaunator::EMPTY {
            continue;
        }
        let t1 = e / 3;
        let t2 = opp / 3;
        let key = if t1 < t2 { (t1, t2) } else { (t2, t1) };
        if seen_edges.insert(key) {
            voronoi_edges.push([t1, t2]);
        }
    }

    // 6) Quad mesh: for each Delaunay edge with opposite halfedge,
    //    form a quad: red(v1) - blue(t1) - red(v2) - blue(t2)
    let mut quads: Vec<[usize; 4]> = Vec::new();
    let mut seen_quad_edges = std::collections::HashSet::new();

    for e in 0..halfedges.len() {
        let opp = halfedges[e];
        if opp == delaunator::EMPTY {
            continue;
        }
        let v1 = result.triangles[e];
        let v2 = result.triangles[if e % 3 == 2 { e - 2 } else { e + 1 }];
        let edge_key = if v1 < v2 { (v1, v2) } else { (v2, v1) };
        if !seen_quad_edges.insert(edge_key) {
            continue;
        }
        let t1 = e / 3;
        let t2 = opp / 3;
        // Quad: red(v1), blue(t1), red(v2), blue(t2)
        quads.push([v1, t1, v2, t2]);
    }

    // 7) Mountain peak seeds using second Bridson pass
    let coarse_pts = bridson_poisson_disk(peak_r, margin, 1.0 - margin, 30, &mut rng);

    // Build kd-tree from interior points
    let mut tree = kdtree::KdTree::new(2);
    for (i, p) in interior_pts.iter().enumerate() {
        tree.add([p.x, p.y], i).unwrap();
    }

    let mut peak_indices: Vec<usize> = Vec::new();
    let mut peak_set = std::collections::HashSet::new();
    for cp in &coarse_pts {
        if let Ok(nearest) = tree.nearest(&[cp.x, cp.y], 1, &kdtree::distance::squared_euclidean) {
            let idx = *nearest[0].1;
            if peak_set.insert(idx) {
                peak_indices.push(idx);
            }
        }
    }

    MeshData {
        points: all_points,
        point_kinds,
        triangles,
        voronoi_vertices,
        voronoi_edges,
        quads,
        peak_indices,
    }
}

// ---- Visualization modes ----

#[derive(Clone, Copy, PartialEq, Eq)]
enum ViewMode {
    Points,
    Delaunay,
    Voronoi,
    QuadMesh,
    Peaks,
}

struct App {
    mesh: MeshData,
    mode: ViewMode,
    r: f32,
    peak_r: f32,
    seed: u64,
    needs_rebuild: bool,
}

impl App {
    fn new() -> Self {
        let r = 0.008;
        let peak_r = 0.06;
        let seed = 42;
        let mesh = build_mesh(r as f64, peak_r as f64, seed);
        Self {
            mesh,
            mode: ViewMode::Points,
            r: r as f32,
            peak_r: peak_r as f32,
            seed,
            needs_rebuild: false,
        }
    }
}

impl eframe::App for App {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        if self.needs_rebuild {
            self.mesh = build_mesh(self.r as f64, self.peak_r as f64, self.seed);
            self.needs_rebuild = false;
        }

        egui::SidePanel::left("controls").min_width(220.0).show(ctx, |ui| {
            ui.heading("Procedural Island Gen (I)");
            ui.separator();

            ui.label("View Mode:");
            if ui.selectable_label(self.mode == ViewMode::Points, "Seed Points").clicked() {
                self.mode = ViewMode::Points;
            }
            if ui.selectable_label(self.mode == ViewMode::Delaunay, "Delaunay Triangulation").clicked() {
                self.mode = ViewMode::Delaunay;
            }
            if ui.selectable_label(self.mode == ViewMode::Voronoi, "Voronoi Diagram").clicked() {
                self.mode = ViewMode::Voronoi;
            }
            if ui.selectable_label(self.mode == ViewMode::QuadMesh, "Quad Mesh").clicked() {
                self.mode = ViewMode::QuadMesh;
            }
            if ui.selectable_label(self.mode == ViewMode::Peaks, "Mountain Peaks").clicked() {
                self.mode = ViewMode::Peaks;
            }

            ui.separator();
            ui.label(format!("Points: {}", self.mesh.points.len()));
            ui.label(format!("Triangles: {}", self.mesh.triangles.len()));
            ui.label(format!("Voronoi edges: {}", self.mesh.voronoi_edges.len()));
            ui.label(format!("Quads: {}", self.mesh.quads.len()));
            ui.label(format!("Peaks: {}", self.mesh.peak_indices.len()));

            ui.separator();
            ui.label("Parameters:");

            let old_r = self.r;
            ui.add(egui::Slider::new(&mut self.r, 0.004..=0.03).text("r (spacing)").logarithmic(true));
            if (self.r - old_r).abs() > 1e-6 { self.needs_rebuild = true; }

            let old_pr = self.peak_r;
            ui.add(egui::Slider::new(&mut self.peak_r, 0.02..=0.15).text("R (peak spacing)").logarithmic(true));
            if (self.peak_r - old_pr).abs() > 1e-6 { self.needs_rebuild = true; }

            let old_seed = self.seed;
            let mut seed_i32 = self.seed as i32;
            ui.add(egui::Slider::new(&mut seed_i32, 0..=999).text("Seed"));
            self.seed = seed_i32 as u64;
            if self.seed != old_seed { self.needs_rebuild = true; }

            if ui.button("Regenerate").clicked() {
                self.needs_rebuild = true;
            }
        });

        egui::CentralPanel::default().show(ctx, |ui| {
            let available = ui.available_size();
            let size = available.x.min(available.y) - 20.0;
            let (response, painter) = ui.allocate_painter(
                egui::Vec2::new(size, size),
                egui::Sense::hover(),
            );
            let rect = response.rect;

            // Background
            painter.rect_filled(rect, 0.0, egui::Color32::from_rgb(20, 20, 30));

            let to_screen = |p: &Point| -> egui::Pos2 {
                // Map [−r, 1+r] to screen rect (to show exterior ring)
                let margin = self.r as f64;
                let domain_min = -margin;
                let domain_size = 1.0 + 2.0 * margin;
                let sx = rect.left() + ((p.x - domain_min) / domain_size) as f32 * rect.width();
                let sy = rect.top() + ((p.y - domain_min) / domain_size) as f32 * rect.height();
                egui::Pos2::new(sx, sy)
            };

            let mesh = &self.mesh;
            let point_r = (1.5_f32).max(size / 600.0);

            match self.mode {
                ViewMode::Points => {
                    // Draw domain boundary
                    let tl = to_screen(&Point::new(0.0, 0.0));
                    let br = to_screen(&Point::new(1.0, 1.0));
                    painter.rect_stroke(
                        egui::Rect::from_two_pos(tl, br),
                        egui::Rounding::ZERO,
                        egui::Stroke::new(1.0, egui::Color32::from_rgb(80, 80, 80)),
                        egui::StrokeKind::Outside,
                    );

                    for (i, p) in mesh.points.iter().enumerate() {
                        let color = match mesh.point_kinds[i] {
                            PointKind::Interior => egui::Color32::WHITE,
                            PointKind::Boundary => egui::Color32::from_rgb(100, 220, 100),
                            PointKind::Exterior => egui::Color32::from_rgb(220, 80, 80),
                        };
                        painter.circle_filled(to_screen(p), point_r, color);
                    }
                }
                ViewMode::Delaunay => {
                    // Draw triangulation edges
                    let edge_color = egui::Color32::from_rgba_premultiplied(100, 150, 200, 60);
                    for tri in &mesh.triangles {
                        for j in 0..3 {
                            let a = to_screen(&mesh.points[tri[j]]);
                            let b = to_screen(&mesh.points[tri[(j + 1) % 3]]);
                            painter.line_segment([a, b], egui::Stroke::new(0.5, edge_color));
                        }
                    }
                    // Draw red points
                    for p in &mesh.points {
                        painter.circle_filled(to_screen(p), point_r * 0.8, egui::Color32::from_rgb(220, 80, 80));
                    }
                }
                ViewMode::Voronoi => {
                    // Draw Voronoi edges
                    let edge_color = egui::Color32::from_rgba_premultiplied(100, 200, 150, 80);
                    for vedge in &mesh.voronoi_edges {
                        let a = to_screen(&mesh.voronoi_vertices[vedge[0]]);
                        let b = to_screen(&mesh.voronoi_vertices[vedge[1]]);
                        painter.line_segment([a, b], egui::Stroke::new(0.8, edge_color));
                    }
                    // Draw blue Voronoi vertices
                    for vv in &mesh.voronoi_vertices {
                        painter.circle_filled(to_screen(vv), point_r * 0.6, egui::Color32::from_rgb(80, 140, 255));
                    }
                    // Draw red seed points
                    for p in &mesh.points {
                        painter.circle_filled(to_screen(p), point_r * 0.6, egui::Color32::from_rgb(220, 80, 80));
                    }
                }
                ViewMode::QuadMesh => {
                    // Draw quads as 4-edge loops
                    let edge_color = egui::Color32::from_rgba_premultiplied(180, 160, 100, 80);
                    for quad in &mesh.quads {
                        // quad: [red_v1, blue_t1, red_v2, blue_t2]
                        let r1 = to_screen(&mesh.points[quad[0]]);
                        let b1 = to_screen(&mesh.voronoi_vertices[quad[1]]);
                        let r2 = to_screen(&mesh.points[quad[2]]);
                        let b2 = to_screen(&mesh.voronoi_vertices[quad[3]]);
                        painter.line_segment([r1, b1], egui::Stroke::new(0.5, edge_color));
                        painter.line_segment([b1, r2], egui::Stroke::new(0.5, edge_color));
                        painter.line_segment([r2, b2], egui::Stroke::new(0.5, edge_color));
                        painter.line_segment([b2, r1], egui::Stroke::new(0.5, edge_color));
                    }
                    // Red vertices
                    for p in &mesh.points {
                        painter.circle_filled(to_screen(p), point_r * 0.7, egui::Color32::from_rgb(220, 80, 80));
                    }
                    // Blue vertices
                    for vv in &mesh.voronoi_vertices {
                        painter.circle_filled(to_screen(vv), point_r * 0.5, egui::Color32::from_rgb(80, 140, 255));
                    }
                }
                ViewMode::Peaks => {
                    // Draw all interior points
                    for (i, p) in mesh.points.iter().enumerate() {
                        if mesh.point_kinds[i] == PointKind::Interior {
                            painter.circle_filled(to_screen(p), point_r * 0.6, egui::Color32::from_rgb(120, 120, 120));
                        }
                    }
                    // Highlight peaks
                    for &pi in &mesh.peak_indices {
                        painter.circle_filled(to_screen(&mesh.points[pi]), point_r * 2.5, egui::Color32::from_rgb(255, 200, 50));
                    }
                }
            }
        });
    }
}
