//! Photorealistic rendering of the star: a per-pixel ray tracer on the CPU.
//!
//! Pure `std` (no egui, no model types), so it can be tested on its own. The
//! caller hands in the radial profile as plain arrays and gets RGBA pixels.
//!
//! What is physical and what is illustrative:
//!
//! * Colour: Planck spectra integrated with the CIE 1931 colour-matching
//!   functions (multi-lobe fit of Wyman, Sloan & Shirley 2013) and converted
//!   to linear sRGB, then exposed like a camera (auto exposure on the disc
//!   centre) and tone mapped (ACES filmic curve).
//! * Limb darkening and limb reddening: Eddington–Barbier, I(μ) ≈ B(T(τ = μ))
//!   with the grey-atmosphere T⁴(τ) = ¾ T_eff⁴ (τ + ⅔), per colour channel.
//! * Gravity darkening and the Roche shape of a rotating star, from tables
//!   of the local T_eff(θ) and radius x(θ) supplied by the caller.
//! * Granulation (convective envelopes only): a cellular pattern with cells
//!   of 8 pressure scale heights at the photosphere (the solar granules are
//!   about 1 Mm ≈ 7 H_P), lanes about 6% cooler. The pattern is
//!   illustrative; its scale follows the model.
//! * Cut faces: the gas glows on an incandescence scale: the colour of a
//!   black body at T_d = 0.45 T_eff · 4.4^(s^2.5), s = ln(T/T_eff) / ln(T_c/T_eff),
//!   brightness ∝ √Y(T_d). Hotter gas is brighter and bluer; the scale is
//!   logarithmic so the whole range from the photosphere (dim orange) to the
//!   centre (white) stays visible.
//!   Convective zones carry a turbulent pattern with cells of one mixing
//!   length α H_P; radiative zones are smooth.

use std::f32::consts::{PI, TAU};
use std::sync::OnceLock;

pub type V3 = [f32; 3];

fn dot(a: V3, b: V3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn scale(a: V3, s: f32) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn len(a: V3) -> f32 {
    dot(a, a).sqrt()
}
fn normalize(a: V3) -> V3 {
    scale(a, 1.0 / len(a).max(1e-12))
}
fn smoothstep(e0: f32, e1: f32, x: f32) -> f32 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}
fn mix3(a: [f32; 3], b: [f32; 3], w: f32) -> [f32; 3] {
    [a[0] + w * (b[0] - a[0]), a[1] + w * (b[1] - a[1]), a[2] + w * (b[2] - a[2])]
}

// ---------------------------------------------------------------------------
// Black-body colour

const LOG_T_MIN: f32 = 2.8;
const LOG_T_MAX: f32 = 6.6;
const PLANCK_N: usize = 1024;

/// CIE 1931 colour-matching functions, multi-lobe Gaussian fit (Wyman et al. 2013).
fn cie_xyz(lambda_nm: f64) -> [f64; 3] {
    let g = |mu: f64, s1: f64, s2: f64| {
        let s = if lambda_nm < mu { s1 } else { s2 };
        (-0.5 * ((lambda_nm - mu) / s).powi(2)).exp()
    };
    [
        1.056 * g(599.8, 37.9, 31.0) + 0.362 * g(442.0, 16.0, 26.7) - 0.065 * g(501.1, 20.4, 26.2),
        0.821 * g(568.8, 46.9, 40.5) + 0.286 * g(530.9, 16.3, 31.1),
        1.217 * g(437.0, 11.8, 36.0) + 0.681 * g(459.0, 26.0, 13.8),
    ]
}

/// XYZ of a black body at `t` [K] (arbitrary but fixed units).
fn planck_xyz(t: f64) -> [f64; 3] {
    const C2: f64 = 1.438_777e7; // second radiation constant [nm K]
    let mut xyz = [0.0; 3];
    let mut lambda = 380.0;
    while lambda <= 780.0 {
        let x = C2 / (lambda * t);
        let b = if x > 700.0 { 0.0 } else { 1.0 / (lambda.powi(5) * x.exp_m1()) };
        for (acc, c) in xyz.iter_mut().zip(cie_xyz(lambda)) {
            *acc += b * c;
        }
        lambda += 5.0;
    }
    // Scale so that numbers stay in f32 range across the table.
    xyz.map(|v| v * 1e14)
}

fn xyz_to_linear_srgb(c: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = c;
    [3.2406 * x - 1.5372 * y - 0.4986 * z, -0.9689 * x + 1.8758 * y + 0.0415 * z, 0.0557 * x - 0.2040 * y + 1.0570 * z]
}

/// Table of (linear sRGB radiance, luminance Y) over log10 T.
fn planck_table() -> &'static [([f32; 3], f32)] {
    static TABLE: OnceLock<Vec<([f32; 3], f32)>> = OnceLock::new();
    TABLE.get_or_init(|| {
        (0..PLANCK_N)
            .map(|i| {
                let lt = LOG_T_MIN as f64 + (LOG_T_MAX - LOG_T_MIN) as f64 * i as f64 / (PLANCK_N - 1) as f64;
                let xyz = planck_xyz(10f64.powf(lt));
                let rgb = xyz_to_linear_srgb(xyz);
                // Out-of-gamut (deep red) components are clipped at zero.
                (rgb.map(|v| v.max(0.0) as f32), xyz[1] as f32)
            })
            .collect()
    })
}

/// Linear sRGB radiance and luminance of a black body at `t` [K].
pub fn planck_rgb(t: f32) -> ([f32; 3], f32) {
    let table = planck_table();
    let x = (t.max(1.0).log10() - LOG_T_MIN) / (LOG_T_MAX - LOG_T_MIN) * (PLANCK_N - 1) as f32;
    let x = x.clamp(0.0, (PLANCK_N - 1) as f32);
    let i = (x as usize).min(PLANCK_N - 2);
    let w = x - i as f32;
    let (a, ya) = table[i];
    let (b, yb) = table[i + 1];
    (mix3(a, b, w), ya + w * (yb - ya))
}

/// Black-body chromaticity at `t`, scaled to luminance 1.
pub fn planck_chroma(t: f32) -> [f32; 3] {
    let (c, y) = planck_rgb(t);
    scale(c, 1.0 / y.max(1e-30))
}

/// ACES filmic tone curve (Narkowicz 2015 fit).
fn aces(x: f32) -> f32 {
    let x = x.max(0.0);
    ((x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14)).clamp(0.0, 1.0)
}

fn srgb_encode(c: f32) -> u8 {
    let c = c.clamp(0.0, 1.0);
    let s = if c <= 0.003_130_8 { 12.92 * c } else { 1.055 * c.powf(1.0 / 2.4) - 0.055 };
    (s * 255.0 + 0.5) as u8
}

// ---------------------------------------------------------------------------
// Noise

fn hash(x: i32, y: i32, z: i32, seed: u32) -> u32 {
    let mut h = (x as u32).wrapping_mul(0x8da6_b343)
        ^ (y as u32).wrapping_mul(0xd816_3841)
        ^ (z as u32).wrapping_mul(0xcb1a_b31f)
        ^ seed.wrapping_mul(0x9e37_79b9);
    h ^= h >> 15;
    h = h.wrapping_mul(0x2c1b_3c6d);
    h ^= h >> 12;
    h = h.wrapping_mul(0x297a_2d39);
    h ^= h >> 15;
    h
}

fn hash01(x: i32, y: i32, z: i32, seed: u32) -> f32 {
    (hash(x, y, z, seed) >> 8) as f32 / (1u32 << 24) as f32
}

/// Value noise in [−1, 1] with a quintic fade.
fn value_noise(p: V3, seed: u32) -> f32 {
    let fl = p.map(f32::floor);
    let i = fl.map(|v| v as i32);
    let f = [p[0] - fl[0], p[1] - fl[1], p[2] - fl[2]];
    let u = f.map(|t| t * t * t * (t * (t * 6.0 - 15.0) + 10.0));
    let v = |dx: i32, dy: i32, dz: i32| hash01(i[0] + dx, i[1] + dy, i[2] + dz, seed) * 2.0 - 1.0;
    let lerp = |a: f32, b: f32, t: f32| a + t * (b - a);
    let x00 = lerp(v(0, 0, 0), v(1, 0, 0), u[0]);
    let x10 = lerp(v(0, 1, 0), v(1, 1, 0), u[0]);
    let x01 = lerp(v(0, 0, 1), v(1, 0, 1), u[0]);
    let x11 = lerp(v(0, 1, 1), v(1, 1, 1), u[0]);
    lerp(lerp(x00, x10, u[1]), lerp(x01, x11, u[1]), u[2])
}

/// Fractal sum of value noise, roughly in [−1, 1].
fn fbm(p: V3, octaves: u32, seed: u32) -> f32 {
    let (mut sum, mut amp, mut norm, mut q) = (0.0, 0.5, 0.0, p);
    for o in 0..octaves {
        sum += amp * value_noise(q, seed.wrapping_add(o * 7919));
        norm += amp;
        amp *= 0.5;
        q = [q[0] * 2.03 + 1.7, q[1] * 2.01 - 3.1, q[2] * 1.97 + 0.6];
    }
    sum / norm
}

/// Cellular (Worley) noise with slowly moving feature points: distances to
/// the nearest and second-nearest point.
fn worley(p: V3, t: f32, seed: u32) -> (f32, f32, f32) {
    let c = p.map(|v| v.floor() as i32);
    let (mut f1, mut f2, mut id) = (f32::MAX, f32::MAX, 0.0);
    for dx in -1..=1 {
        for dy in -1..=1 {
            for dz in -1..=1 {
                let (x, y, z) = (c[0] + dx, c[1] + dy, c[2] + dz);
                let jitter = |k: u32| {
                    let ph = hash01(x, y, z, seed.wrapping_add(k)) * TAU;
                    0.5 + 0.38 * (t * (0.6 + 0.3 * hash01(x, y, z, seed.wrapping_add(k + 11))) + ph).sin()
                };
                let fp = [x as f32 + jitter(1), y as f32 + jitter(2), z as f32 + jitter(3)];
                let d = [fp[0] - p[0], fp[1] - p[1], fp[2] - p[2]];
                let dist = dot(d, d);
                if dist < f1 {
                    f2 = f1;
                    f1 = dist;
                    id = hash01(x, y, z, seed.wrapping_add(29));
                } else if dist < f2 {
                    f2 = dist;
                }
            }
        }
    }
    (f1.sqrt(), f2.sqrt(), id)
}

// ---------------------------------------------------------------------------
// Inputs

/// Radial structure needed for the picture (plain arrays, centre to surface).
pub struct StarData {
    /// r/R, increasing.
    pub rn: Vec<f64>,
    /// Temperature [K].
    pub t: Vec<f64>,
    /// Pressure scale height [cm].
    pub hp: Vec<f64>,
    pub convective: Vec<bool>,
    /// Photospheric radius [cm].
    pub radius_cm: f64,
    pub teff: f64,
    pub alpha_mlt: f64,
    /// Radius of the core ball (r/R), 0 = none.
    pub r_core: f64,
    pub core_convective: bool,
    pub envelope_convective: bool,
}

/// Rotation tables over u = |cos θ| ∈ [0, 1] (θ: colatitude from the spin axis y).
pub struct Spin {
    /// Surface radius over the polar radius, x(θ).
    pub x: Vec<f32>,
    /// Local effective temperature [K].
    pub teff: Vec<f32>,
    /// Radial and θ components of the effective gravity (for the surface normal).
    pub g_r: Vec<f32>,
    pub g_t: Vec<f32>,
}

impl Spin {
    fn lookup(table: &[f32], u: f32) -> f32 {
        let x = u.clamp(0.0, 1.0) * (table.len() - 1) as f32;
        let i = (x as usize).min(table.len() - 2);
        let w = x - i as f32;
        table[i] + w * (table[i + 1] - table[i])
    }
    fn x_at(&self, p: V3) -> f32 {
        Self::lookup(&self.x, (p[1] / len(p).max(1e-12)).abs())
    }
}

/// A non-radial surface pattern Re Y_l^m e^{−iωt}, sampled on θ (rows) × φ (columns).
pub struct ModePattern<'a> {
    pub values: &'a [f32],
    pub n_theta: usize,
    pub n_phi: usize,
}

impl ModePattern<'_> {
    fn at(&self, theta: f32, phi: f32) -> f32 {
        let y = (theta / PI).clamp(0.0, 1.0) * (self.n_theta - 1) as f32;
        let x = (phi.rem_euclid(TAU) / TAU) * self.n_phi as f32;
        let (i, j) = ((y as usize).min(self.n_theta - 2), x as usize % self.n_phi);
        let (wy, wx) = (y - i as f32, x - x.floor());
        let j1 = (j + 1) % self.n_phi;
        let v = |i: usize, j: usize| self.values[i * self.n_phi + j];
        let a = v(i, j) + wx * (v(i, j1) - v(i, j));
        let b = v(i + 1, j) + wx * (v(i + 1, j1) - v(i + 1, j));
        a + wy * (b - a)
    }
}

/// One frame.
pub struct FrameParams<'a> {
    pub width: usize,
    pub height: usize,
    /// view = rot · model; +z towards the viewer, +y up on screen.
    pub rot: [[f32; 3]; 3],
    /// Star centre in pixels.
    pub center_px: [f32; 2],
    /// Pixels per (polar, static) stellar radius.
    pub scale_px: f32,
    /// Animation time [s].
    pub time: f32,
    /// Remove the octant x, y, z > 0 to show the interior.
    pub cut: bool,
    /// Radial pulsation: ξ(r)/ξ(R) on the profile grid and A·sin(phase).
    pub pulse: Option<(&'a [f32], f32)>,
    /// Factor on the surface temperature (pulsation brightness).
    pub teff_factor: f32,
    pub spin: Option<&'a Spin>,
    pub mode: Option<ModePattern<'a>>,
    /// Exposure correction in stops.
    pub exposure_ev: f32,
    /// Strength of the glow (lens bloom) around the disc, 0 = off.
    pub glow: f32,
    /// Faint background stars.
    pub starfield: bool,
}

/// What a pixel's ray hits first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HitKind {
    Surface,
    Face(usize),
    Core,
}

#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub kind: HitKind,
    /// Model-space point (deformed, displaced).
    pub p: V3,
    /// Physical radius r/R of the gas seen there.
    pub r: f32,
}

// ---------------------------------------------------------------------------
// Renderer

/// Per-model precomputed data.
pub struct Renderer {
    rn: Vec<f32>,
    log_t: Vec<f32>,
    convective: Vec<bool>,
    /// Mixing length α H_P / R.
    ell: Vec<f32>,
    /// Number of mixing lengths from the centre, u = ∫ dr / ℓ.
    cells: Vec<f32>,
    /// r/ℓ at u = 0, 1, 2, …: the angular scale of each band of convective
    /// cells (held fixed within a band, so the pattern is not sheared).
    band_k: Vec<f32>,
    teff: f32,
    /// ln(T_c / T_eff): normalises the brightness scale of the cut faces.
    ln_tc: f32,
    /// Granules per stellar radius.
    gran_freq: f32,
    envelope_convective: bool,
    r_core: f32,
    core_convective: bool,
}

/// Exposed linear luminance of the disc centre (before the tone curve).
const DISC_CENTRE: f32 = 0.65;
/// Colour saturation of the "camera" (1 = colorimetric).
const SATURATION: f32 = 1.35;

/// Per-frame values shared by every pixel.
struct FrameCtx<'a> {
    r: &'a Renderer,
    f: &'a FrameParams<'a>,
    /// Displayed radius of every profile point (with pulsation).
    disp: Vec<f32>,
    view_dir: V3,
    exposure: f32,
    face_lum: f32,
    /// Luminance of a black body at T_eff (brightness reference of the cut faces).
    y_teff: f32,
    surface_chroma: [f32; 3],
    /// Largest x(θ) of the rotating shape (1 without rotation).
    x_max: f32,
}

impl Renderer {
    pub fn new(d: &StarData) -> Self {
        let n = d.rn.len();
        assert!(n >= 2 && d.t.len() == n && d.hp.len() == n && d.convective.len() == n);
        let rn: Vec<f32> = d.rn.iter().map(|&r| r as f32).collect();
        let log_t: Vec<f32> = d.t.iter().map(|&t| t.max(1.0).log10() as f32).collect();
        // H_P diverges at the centre (g → 0): cap the mixing length there.
        let ell: Vec<f32> =
            d.hp.iter()
                .map(|&h| {
                    let l = (d.alpha_mlt * h / d.radius_cm) as f32;
                    if l.is_finite() && l > 0.0 { l.clamp(2e-5, 0.6) } else { 0.6 }
                })
                .collect();
        let mut cells = vec![0.0f32; n];
        for i in 1..n {
            let dr = rn[i] - rn[i - 1];
            cells[i] = cells[i - 1] + dr * 0.5 * (1.0 / ell[i] + 1.0 / ell[i - 1]);
        }
        let mut band_k = Vec::new();
        for i in 1..n {
            while (band_k.len() as f32) <= cells[i] && band_k.len() < 400_000 {
                let u = band_k.len() as f32;
                let w = ((u - cells[i - 1]) / (cells[i] - cells[i - 1]).max(1e-12)).clamp(0.0, 1.0);
                let r = rn[i - 1] + w * (rn[i] - rn[i - 1]);
                let l = ell[i - 1] + w * (ell[i] - ell[i - 1]);
                band_k.push((r / l).max(0.5));
            }
        }
        if band_k.is_empty() {
            band_k.push(1.0);
        }
        band_k.push(*band_k.last().unwrap());
        let t_c = d.t[0].max(d.teff * 1.01);
        let hp_surf = if d.hp[n - 1].is_finite() { d.hp[n - 1].max(1.0) } else { d.radius_cm * 1e-3 };
        let gran_freq = (d.radius_cm / (8.0 * hp_surf)) as f32;
        Self {
            rn,
            log_t,
            convective: d.convective.clone(),
            ell,
            cells,
            band_k,
            teff: d.teff as f32,
            ln_tc: (t_c / d.teff).ln() as f32,
            gran_freq: gran_freq.clamp(0.5, 5e4),
            envelope_convective: d.envelope_convective,
            r_core: d.r_core as f32,
            core_convective: d.core_convective,
        }
    }

    /// Granule size [cm] used for the surface pattern.
    pub fn granule_size_cm(&self, radius_cm: f64) -> f64 {
        radius_cm / self.gran_freq as f64
    }

    /// Turbulent convection pattern at u = ∫ dr/ℓ and in-plane angle φ: cells
    /// one mixing length across, slightly elongated radially (plumes).
    fn convection(&self, u: f32, phi: f32, t: f32, face: u32) -> f32 {
        let band = |i: usize| {
            let k = self.band_k[i.min(self.band_k.len() - 1)];
            let q = [u * 0.7, phi * k, t + face as f32 * 17.0];
            let warp = fbm(scale(q, 0.45), 2, 3 + i as u32 * 13);
            let q = add(q, [0.6 * warp, 0.9 * warp, 0.0]);
            // Rising (hot) cores and cool narrow downflows.
            let n = fbm(q, 3, 9 + i as u32 * 13);
            n + 0.35 * n.abs() - 0.15
        };
        let i = u.max(0.0).floor() as usize;
        let w = smoothstep(0.0, 1.0, u.max(0.0) - i as f32);
        band(i) * (1.0 - w) + band(i + 1) * w
    }

    /// Index and weight for linear interpolation at r/R.
    fn locate(&self, r: f32) -> (usize, f32) {
        let i = self.rn.partition_point(|&x| x < r).clamp(1, self.rn.len() - 1);
        let w = ((r - self.rn[i - 1]) / (self.rn[i] - self.rn[i - 1]).max(1e-12)).clamp(0.0, 1.0);
        (i, w)
    }

    fn temperature(&self, r: f32) -> f32 {
        let (i, w) = self.locate(r);
        10f32.powf(self.log_t[i - 1] + w * (self.log_t[i] - self.log_t[i - 1]))
    }

    fn frame<'a>(&'a self, f: &'a FrameParams<'a>) -> FrameCtx<'a> {
        let disp = match f.pulse {
            Some((xi, a)) if xi.len() == self.rn.len() => {
                let mut d: Vec<f32> = self.rn.iter().zip(xi).map(|(&r, &x)| r * (1.0 + a * x)).collect();
                // Keep it monotonic for the inverse lookup.
                for i in 1..d.len() {
                    d[i] = d[i].max(d[i - 1] + 1e-7);
                }
                d
            }
            _ => self.rn.clone(),
        };
        // Auto exposure: disc centre at μ = 1 maps to a mid-high grey.
        let t_centre = self.teff * 1.25f32.powf(0.25);
        let (_, y_ref) = planck_rgb(t_centre);
        let exposure = DISC_CENTRE * 2f32.powf(f.exposure_ev) / y_ref.max(1e-30);
        FrameCtx {
            r: self,
            f,
            disp,
            view_dir: f.rot[2],
            exposure,
            face_lum: 0.75 * 2f32.powf(f.exposure_ev),
            y_teff: planck_rgb(self.teff).1,
            surface_chroma: planck_chroma(self.teff),
            x_max: f.spin.map_or(1.0, |s| s.x.iter().cloned().fold(1.0, f32::max)),
        }
    }

    /// Render into RGBA8 (`width · height · 4` bytes), using all cores.
    pub fn render(&self, f: &FrameParams<'_>, out: &mut [u8]) {
        assert_eq!(out.len(), f.width * f.height * 4);
        let ctx = self.frame(f);
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).clamp(1, 16);
        let rows_per = f.height.div_ceil(threads * 4).max(1);
        let chunks: Vec<(usize, &mut [u8])> =
            out.chunks_mut(rows_per * f.width * 4).enumerate().map(|(k, c)| (k * rows_per, c)).collect();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let chunks = std::sync::Mutex::new(chunks.into_iter().map(Some).collect::<Vec<_>>());
        std::thread::scope(|s| {
            for _ in 0..threads {
                s.spawn(|| {
                    loop {
                        let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let item = {
                            let mut guard = chunks.lock().unwrap();
                            match guard.get_mut(k) {
                                Some(slot) => slot.take(),
                                None => break,
                            }
                        };
                        if let Some((y0, buf)) = item {
                            for (row, line) in buf.chunks_mut(f.width * 4).enumerate() {
                                let y = y0 + row;
                                for (x, px) in line.chunks_mut(4).enumerate() {
                                    let c = ctx.pixel(x as f32 + 0.5, y as f32 + 0.5, x, y);
                                    px[0] = srgb_encode(c[0]);
                                    px[1] = srgb_encode(c[1]);
                                    px[2] = srgb_encode(c[2]);
                                    px[3] = 255;
                                }
                            }
                        }
                    }
                });
            }
        });
    }

    /// What is seen at pixel (x, y) (for hover read-outs).
    pub fn pick(&self, f: &FrameParams<'_>, x: f32, y: f32) -> Option<Hit> {
        let ctx = self.frame(f);
        let (o, d) = ctx.ray(x, y);
        ctx.trace(o, d)
    }
}

impl FrameCtx<'_> {
    /// Ray through pixel centre (x, y) in model space: origin in front of the star, unit direction.
    fn ray(&self, x: f32, y: f32) -> (V3, V3) {
        let f = self.f;
        let qx = (x - f.center_px[0]) / f.scale_px;
        let qy = -(y - f.center_px[1]) / f.scale_px;
        let m = &f.rot;
        // Model = Rᵀ · view.
        let o = [m[0][0] * qx + m[1][0] * qy, m[0][1] * qx + m[1][1] * qy, m[0][2] * qx + m[1][2] * qy];
        let o = add(o, scale(self.view_dir, 10.0));
        (o, scale(self.view_dir, -1.0))
    }

    /// Displayed radius of the surface (scale 1) or of the core, in direction p.
    fn shape(&self, p: V3) -> f32 {
        self.f.spin.map_or(1.0, |s| s.x_at(p))
    }

    /// First entry of the ray into the (convex) body |p| ≤ base · x(θ).
    fn enter(&self, o: V3, d: V3, base: f32) -> Option<f32> {
        let b = dot(o, d);
        let oo = dot(o, o);
        let sphere = |r: f32| {
            let disc = b * b - (oo - r * r);
            (disc >= 0.0).then(|| (-b - disc.sqrt(), -b + disc.sqrt()))
        };
        let Some(spin) = self.f.spin else {
            return sphere(base).map(|(t0, _)| t0);
        };
        let (t0, t1) = sphere(base * self.x_max)?;
        let g = |t: f32| {
            let p = add(o, scale(d, t));
            len(p) - base * spin.x_at(p)
        };
        // An inner point: the inner sphere (x ≥ 1), else the lowest of a few samples.
        let inner = match sphere(base) {
            Some((ti, _)) => ti,
            None => {
                let (mut best, mut tb) = (f32::MAX, t0);
                for k in 1..12 {
                    let t = t0 + (t1 - t0) * k as f32 / 12.0;
                    let v = g(t);
                    if v < best {
                        best = v;
                        tb = t;
                    }
                }
                if best > 0.0 {
                    return None;
                }
                tb
            }
        };
        // Illinois (modified regula falsi): g(lo) ≥ 0 ≥ g(hi).
        let (mut lo, mut hi) = (t0, inner);
        let (mut glo, mut ghi) = (g(lo).max(0.0), g(hi).min(0.0));
        let mut side = 0;
        for _ in 0..14 {
            if hi - lo < 1e-6 * (1.0 + base) {
                break;
            }
            let t = if glo - ghi > 1e-12 { (lo * -ghi + hi * glo) / (glo - ghi) } else { 0.5 * (lo + hi) };
            let v = g(t);
            if v > 0.0 {
                lo = t;
                glo = v;
                if side == -1 {
                    ghi *= 0.5;
                }
                side = -1;
            } else {
                hi = t;
                ghi = v;
                if side == 1 {
                    glo *= 0.5;
                }
                side = 1;
            }
        }
        Some(hi)
    }

    fn inside(&self, p: V3, base: f32) -> bool {
        len(p) <= base * self.shape(p) * (1.0 + 1e-5)
    }

    fn surface_base(&self) -> f32 {
        *self.disp.last().unwrap()
    }

    fn core_base(&self) -> f32 {
        if self.r.r_core <= 0.0 {
            return 0.0;
        }
        let (i, w) = self.r.locate(self.r.r_core);
        self.disp[i - 1] + w * (self.disp[i] - self.disp[i - 1])
    }

    /// Physical r/R of a displayed (undeformed) radius.
    fn physical_r(&self, rho: f32) -> f32 {
        let d = &self.disp;
        let i = d.partition_point(|&x| x < rho).clamp(1, d.len() - 1);
        let w = ((rho - d[i - 1]) / (d[i] - d[i - 1]).max(1e-12)).clamp(0.0, 1.0);
        self.r.rn[i - 1] + w * (self.r.rn[i] - self.r.rn[i - 1])
    }

    fn trace(&self, o: V3, d: V3) -> Option<Hit> {
        let base = self.surface_base();
        let t_in = self.enter(o, d, base)?;
        let p_in = add(o, scale(d, t_in));
        let in_notch = |p: V3| p[0] > 0.0 && p[1] > 0.0 && p[2] > 0.0;
        if !self.f.cut || !in_notch(p_in) {
            return Some(Hit { kind: HitKind::Surface, p: p_in, r: 1.0 });
        }
        // Inside the removed octant: leave it through a cut plane, hit the core, or pass through.
        let mut t_plane = f32::MAX;
        let mut axis = 0;
        for (i, (&oi, &di)) in o.iter().zip(&d).enumerate() {
            if di < 0.0 {
                let t = -oi / di;
                if t > t_in && t < t_plane {
                    t_plane = t;
                    axis = i;
                }
            }
        }
        let core = self.core_base();
        if core > 0.0
            && let Some(tc) = self.enter(o, d, core)
            && tc >= t_in
            && tc < t_plane
        {
            let p = add(o, scale(d, tc));
            return Some(Hit { kind: HitKind::Core, p, r: self.r.r_core });
        }
        if t_plane < f32::MAX {
            let mut p = add(o, scale(d, t_plane));
            p[axis] = 0.0;
            if self.inside(p, base) {
                let rho = len(p) / self.shape(p);
                return Some(Hit { kind: HitKind::Face(axis), p, r: self.physical_r(rho) });
            }
        }
        None
    }

    /// Linear radiance (before exposure) is folded into display-referred
    /// linear colour here; the caller tone maps.
    fn pixel(&self, x: f32, y: f32, ix: usize, iy: usize) -> [f32; 3] {
        let (o, d) = self.ray(x, y);
        let lin = match self.trace(o, d) {
            Some(hit) => match hit.kind {
                HitKind::Surface => self.shade_surface(hit.p),
                HitKind::Face(axis) => self.shade_face(hit.p, hit.r, axis),
                HitKind::Core => self.shade_core(hit.p),
            },
            None => self.background(o, d, ix, iy),
        };
        let y = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2];
        lin.map(|c| aces(y + SATURATION * (c - y)))
    }

    fn shade_surface(&self, p: V3) -> [f32; 3] {
        let f = self.f;
        let r = self.r;
        let dir = normalize(p);
        let cos_t = dir[1].clamp(-1.0, 1.0);
        let theta = cos_t.acos();
        let (mut t_loc, normal) = match f.spin {
            Some(s) => {
                let u = cos_t.abs();
                let gr = Spin::lookup(&s.g_r, u);
                // g_θ is antisymmetric about the equator.
                let gt = Spin::lookup(&s.g_t, u) * if cos_t < 0.0 { -1.0 } else { 1.0 };
                let rho = (dir[0] * dir[0] + dir[2] * dir[2]).sqrt();
                let n = if rho < 1e-6 {
                    dir
                } else {
                    let (st, ct) = (theta.sin(), theta.cos());
                    let (cp, sp) = (dir[0] / rho, dir[2] / rho);
                    let theta_hat = [ct * cp, -st, ct * sp];
                    normalize(add(scale(dir, -gr), scale(theta_hat, -gt)))
                };
                (Spin::lookup(&s.teff, u), n)
            }
            None => (r.teff, dir),
        };
        t_loc *= f.teff_factor;
        if let Some(m) = &f.mode {
            let phi = p[2].atan2(p[0]);
            t_loc *= 1.0 + 0.06 * m.at(theta, phi);
        }
        let mu = dot(normal, self.view_dir).clamp(0.0, 1.0);
        if r.envelope_convective {
            // Granule size on screen, foreshortened towards the limb.
            let cell_px = f.scale_px / r.gran_freq * mu.max(0.05).sqrt();
            let contrast = smoothstep(1.2, 4.0, cell_px);
            if contrast > 0.0 {
                let q = scale(dir, r.gran_freq);
                // Domain warp: irregular granules instead of a honeycomb.
                let w = [
                    fbm(scale(q, 0.7), 2, 41),
                    fbm(add(scale(q, 0.7), [5.2, 1.3, 7.7]), 2, 43),
                    fbm(add(scale(q, 0.7), [2.9, 8.1, 3.4]), 2, 47),
                ];
                let (f1, f2, id) = worley(add(q, scale(w, 0.85)), 0.35 * f.time, 17);
                let lane = smoothstep(0.02, 0.32, f2 - f1);
                // Each granule has its own brightness; centres are hottest.
                let granule = lane * (0.75 + 0.5 * id) * (1.0 - 0.3 * f1.min(1.0));
                let fine = fbm(scale(q, 3.0), 2, 53);
                let meso = fbm(scale(dir, r.gran_freq * 0.2), 2, 5);
                let delta = 0.065 * (granule - 0.55) + 0.012 * fine + 0.02 * meso;
                t_loc *= 1.0 + contrast * delta;
            }
        }
        // Eddington–Barbier: we see down to τ ≈ μ.
        let t_seen = t_loc * (0.75 * (mu + 2.0 / 3.0)).powf(0.25);
        let (rgb, _) = planck_rgb(t_seen);
        // Below μ ≈ 0.02 the grey atmosphere is no longer meaningful; fade the very edge.
        let edge = smoothstep(0.0, 0.03, mu);
        scale(rgb, self.exposure * (0.15 + 0.85 * edge))
    }

    /// Colour of glowing gas at physical radius r on a cut face.
    /// Colour of glowing gas at physical radius r on a cut face, on the
    /// incandescence scale: T_d = 0.45 T_eff · 4.4^(s^2.5) with s = ln(T/T_eff) / ln(T_c/T_eff)
    /// (plus `delta_s` for convective structure); brightness ∝ √Y(T_d).
    fn gas(&self, r: f32, delta_s: f32, view_mu: f32) -> [f32; 3] {
        let t = self.r.temperature(r);
        let s = (t / self.r.teff).max(1e-3).ln() / self.r.ln_tc;
        // Spread the scale: most of the radius has s > 0.5 on a plain log scale.
        let s = (if s > 0.0 { s.powf(2.5) } else { s } + delta_s).clamp(-0.35, 1.15);
        let td = self.r.teff * 0.45 * 4.4f32.powf(s);
        let (rgb, y) = planck_rgb(td);
        let lum = self.face_lum * (y / self.y_teff).max(0.0).sqrt();
        // Slight darkening at grazing angles keeps the three faces readable.
        scale(rgb, lum * (0.9 + 0.1 * view_mu) / y.max(1e-30))
    }

    fn shade_face(&self, p: V3, r: f32, axis: usize) -> [f32; 3] {
        let rr = self.r;
        let (i, w) = rr.locate(r);
        let convective = if w < 0.5 { rr.convective[i - 1] } else { rr.convective[i] };
        let ell = rr.ell[i - 1] + w * (rr.ell[i] - rr.ell[i - 1]);
        let cells = rr.cells[i - 1] + w * (rr.cells[i] - rr.cells[i - 1]);
        // In-plane angle on this face.
        let (a, b) = match axis {
            0 => (p[1], p[2]),
            1 => (p[2], p[0]),
            _ => (p[0], p[1]),
        };
        let phi = b.atan2(a);
        let mut normal = [0.0; 3];
        normal[axis] = 1.0;
        let view_mu = dot(normal, self.view_dir).abs();
        let delta = if convective {
            let px = ell * self.f.scale_px;
            let contrast = smoothstep(0.6, 3.0, px);
            let n = rr.convection(cells, phi, 0.12 * self.f.time, axis as u32);
            0.08 * n * (0.3 + 0.7 * contrast)
        } else {
            0.0
        };
        self.gas(r, delta, view_mu)
    }

    fn shade_core(&self, p: V3) -> [f32; 3] {
        let rr = self.r;
        let n = normalize(p);
        let mu = dot(n, self.view_dir).clamp(0.0, 1.0);
        let delta = if rr.core_convective {
            let (i, w) = rr.locate(rr.r_core * 0.5);
            let ell = rr.ell[i - 1] + w * (rr.ell[i] - rr.ell[i - 1]);
            let q = scale(n, rr.r_core / ell.max(1e-3));
            0.05 * fbm([q[0], q[1] + 0.15 * self.f.time, q[2]], 4, 31)
        } else {
            0.003 * fbm(scale(n, 12.0), 2, 33)
        };
        let c = self.gas(rr.r_core, delta, 1.0);
        // A glowing ball still reads as a sphere: mild limb darkening.
        scale(c, 0.72 + 0.28 * mu)
    }

    fn background(&self, o: V3, d: V3, ix: usize, iy: usize) -> [f32; 3] {
        let f = self.f;
        let mut c = [0.0f32; 3];
        if f.starfield {
            let h = hash01(ix as i32, iy as i32, 0, 101);
            if h > 0.9984 {
                let b = 0.25 * hash01(ix as i32, iy as i32, 1, 103).powi(3);
                let tint = planck_chroma(3500.0 + 9000.0 * hash01(ix as i32, iy as i32, 2, 107));
                c = scale(tint, b);
            }
        }
        if f.glow > 0.0 {
            // Closest approach of the ray to the centre, versus the limb in that direction.
            let tm = -dot(o, d);
            let pc = add(o, scale(d, tm));
            let b = len(pc);
            let limb = self.surface_base() * self.shape(pc);
            let dist_px = (b - limb).max(0.0) * f.scale_px;
            let halo = 0.22 * (-dist_px / 3.0).exp() + 0.03 / (1.0 + (dist_px / 30.0).powi(2));
            let glow = scale(self.surface_chroma, f.glow * halo * DISC_CENTRE * 2f32.powf(f.exposure_ev));
            c = add(c, glow);
        }
        c
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn identity() -> [[f32; 3]; 3] {
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    }

    fn sun_like() -> StarData {
        let n = 200;
        let rn: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
        let t = rn.iter().map(|&r| 1.5e7 * (1.0 - r).powf(2.5) + 5772.0).collect();
        let hp = rn.iter().map(|&r| 6.96e10 * (0.1 * (1.0 - r) + 2e-4)).collect();
        let convective = rn.iter().map(|&r| r > 0.713).collect();
        StarData {
            rn,
            t,
            hp,
            convective,
            radius_cm: 6.96e10,
            teff: 5772.0,
            alpha_mlt: 1.8,
            r_core: 0.2,
            core_convective: false,
            envelope_convective: true,
        }
    }

    fn params(w: usize, h: usize) -> FrameParams<'static> {
        FrameParams {
            width: w,
            height: h,
            rot: identity(),
            center_px: [w as f32 / 2.0, h as f32 / 2.0],
            scale_px: 0.4 * w as f32,
            time: 0.0,
            cut: true,
            pulse: None,
            teff_factor: 1.0,
            spin: None,
            mode: None,
            exposure_ev: 0.0,
            glow: 1.0,
            starfield: true,
        }
    }

    #[test]
    fn blackbody_colours_are_ordered() {
        let red = planck_chroma(3000.0);
        let white = planck_chroma(6500.0);
        let blue = planck_chroma(20000.0);
        assert!(red[0] > red[2], "cool stars are red");
        assert!(blue[2] > blue[0], "hot stars are blue");
        assert!((white[0] - white[2]).abs() / white[1] < 0.15, "6500 K is close to white: {white:?}");
        let (_, y1) = planck_rgb(5000.0);
        let (_, y2) = planck_rgb(10000.0);
        assert!(y2 > y1);
    }

    #[test]
    fn limb_is_darker_and_redder_than_centre() {
        let r = Renderer::new(&sun_like());
        let f = FrameParams { cut: false, ..params(101, 101) };
        let ctx = r.frame(&f);
        let centre = ctx.shade_surface([0.0, 0.0, 1.0]);
        let limb_dir = normalize([0.97, 0.0, 0.2431]);
        let limb = ctx.shade_surface(limb_dir);
        let lum = |c: [f32; 3]| 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
        assert!(lum(limb) < 0.75 * lum(centre));
        assert!(limb[0] / limb[2] > centre[0] / centre[2], "limb reddening");
    }

    #[test]
    fn rays_hit_the_right_parts() {
        let r = Renderer::new(&sun_like());
        // Looking from the open octant's diagonal: the centre of the image sees the core ball.
        let mut f = params(101, 101);
        let v = normalize([1.0, 1.0, 1.0]);
        let x = normalize([1.0, 0.0, -1.0]);
        let y = [v[1] * x[2] - v[2] * x[1], v[2] * x[0] - v[0] * x[2], v[0] * x[1] - v[1] * x[0]];
        f.rot = [x, y, v];
        let centre = r.pick(&f, 50.5, 50.5).unwrap();
        assert_eq!(centre.kind, HitKind::Core);
        // Slightly off-centre: a cut face, deeper than the photosphere.
        let off = r.pick(&f, 50.5 + 0.5 * f.scale_px * 0.6, 50.5).unwrap();
        assert!(matches!(off.kind, HitKind::Face(_)), "{off:?}");
        assert!(off.r > 0.2 && off.r < 1.0);
        // Outside the disc: nothing.
        assert!(r.pick(&f, 0.5, 0.5).is_none());
        // Without the cut: the photosphere.
        f.cut = false;
        assert_eq!(r.pick(&f, 50.5, 50.5).unwrap().kind, HitKind::Surface);
    }

    #[test]
    fn rotating_star_is_oblate() {
        let r = Renderer::new(&sun_like());
        let n = 65;
        let spin = Spin {
            x: (0..n).map(|i| 1.0 + 0.3 * (1.0 - (i as f32 / (n - 1) as f32).powi(2))).collect(),
            teff: vec![5772.0; n],
            g_r: vec![-1.0; n],
            g_t: vec![0.0; n],
        };
        let mut f = params(201, 201);
        f.cut = false;
        f.spin = Some(&spin);
        f.scale_px = 60.0;
        // Equator (x axis) extends to 1.3 R, the pole (y axis) to 1.0 R.
        assert!(r.pick(&f, 100.5 + 1.25 * 60.0, 100.5).is_some());
        assert!(r.pick(&f, 100.5, 100.5 - 1.1 * 60.0).is_none());
        assert!(r.pick(&f, 100.5, 100.5 - 0.95 * 60.0).is_some());
    }

    #[test]
    fn renders_full_frame() {
        let r = Renderer::new(&sun_like());
        let f = params(64, 48);
        let mut buf = vec![0u8; 64 * 48 * 4];
        r.render(&f, &mut buf);
        // Centre pixel is bright, corner pixel nearly black.
        let px = |x: usize, y: usize| &buf[(y * 64 + x) * 4..(y * 64 + x) * 4 + 4];
        assert!(px(32, 24)[0] > 100);
        assert!(px(0, 0)[1] < 40);
        assert!(buf.chunks(4).all(|p| p[3] == 255));
    }
}
