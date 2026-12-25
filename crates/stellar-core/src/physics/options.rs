//! Selectable physics (plans 3.x, 6.x, 7.x). The defaults reproduce the
//! analytic physics of [`super::Physics::analytic`]; the joint assessment
//! (plan 7.7) records what each choice changes.

use serde::{Deserialize, Serialize};

use super::atmosphere::{Atmosphere, IntegratedAtmosphere, TTau};
use super::{Eos, Opacity, eos, opacity, opacity_table};

/// Equation of state.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum EosChoice {
    /// Fully ionised ideal gas + radiation.
    #[default]
    Ideal,
    /// Fermi–Dirac electrons, ideal ions, radiation; full ionisation (plan 6.2).
    Degenerate,
    /// As `Degenerate` with H and He ionisation equilibrium (plan 6.3). Not
    /// complete without pressure ionisation: recombines in dense interiors.
    Ionisation,
    /// Ionisation with the Pols-type pressure-ionisation term (plan 6.4) and
    /// molecular hydrogen (plan 6.5).
    Full,
    /// Paczyński (1983) interpolation, for comparison only (plan 6.5).
    Paczynski,
    /// `Full` with the Coulomb corrections of the ions (plan P.2).
    FullCoulomb,
}

impl EosChoice {
    pub const ALL: [EosChoice; 6] = [
        EosChoice::Ideal,
        EosChoice::Degenerate,
        EosChoice::Ionisation,
        EosChoice::Full,
        EosChoice::FullCoulomb,
        EosChoice::Paczynski,
    ];

    pub fn build(self) -> Box<dyn Eos> {
        match self {
            EosChoice::Ideal => Box::new(eos::IdealGasRadiation),
            EosChoice::Degenerate => Box::new(eos::FermiDiracEos::fully_ionised()),
            EosChoice::Ionisation => Box::new(eos::FermiDiracEos::ionising(false, false)),
            EosChoice::Full => Box::new(eos::FermiDiracEos::ionising(true, true)),
            EosChoice::Paczynski => Box::new(eos::Paczynski),
            EosChoice::FullCoulomb => Box::new(eos::FermiDiracEos::ionising(true, true).with_coulomb()),
        }
    }

    /// Command-line name.
    pub fn key(self) -> &'static str {
        match self {
            EosChoice::Ideal => "ideal",
            EosChoice::Degenerate => "degenerate",
            EosChoice::Ionisation => "ionisation",
            EosChoice::Full => "full",
            EosChoice::Paczynski => "paczynski",
            EosChoice::FullCoulomb => "full-coulomb",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            EosChoice::Ideal => "ideal gas + radiation (fully ionised)",
            EosChoice::Degenerate => "Fermi–Dirac electrons (fully ionised)",
            EosChoice::Ionisation => "Fermi–Dirac + H/He ionisation (no pressure ionisation)",
            EosChoice::Full => "Fermi–Dirac + ionisation + pressure ionisation + H₂",
            EosChoice::Paczynski => "Paczyński interpolation (comparison only)",
            EosChoice::FullCoulomb => "Fermi–Dirac + ionisation + pressure ionisation + H₂ + Coulomb",
        }
    }

    pub fn from_key(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|c| c.key() == s)
    }

    /// The EOSs with Fermi–Dirac electrons: each state needs Fermi–Dirac
    /// integrals and a root find in η, so models and above all evolution runs
    /// are one to two orders of magnitude slower than with the ideal gas.
    /// They are used only when asked for (see [`COMPUTE_WARNING`]).
    pub fn is_fermi_dirac(self) -> bool {
        matches!(self, EosChoice::Degenerate | EosChoice::Ionisation | EosChoice::Full | EosChoice::FullCoulomb)
    }
}

/// Shown (app) or printed (CLI) before the Fermi–Dirac EOS is used.
pub const COMPUTE_WARNING: &str = "The Fermi–Dirac equation of state needs a lot of computing power: \
    the first model takes tens of seconds and every step of an evolution run up to a second (400 points), so a run \
    through the red-giant branch and the helium flash takes about an hour and a half. Use it only when you need degenerate or \
    partially ionised matter (red giants, cool low-mass stars); the ideal gas is enough on the main sequence.";

/// Opacity.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum OpacityChoice {
    /// Kramers + H⁻ + electron scattering formulas.
    #[default]
    Analytic,
    /// OPAL GN93 + Ferguson et al. (2005) tables with Potekhin conduction.
    Tables,
}

impl OpacityChoice {
    pub const ALL: [OpacityChoice; 2] = [OpacityChoice::Analytic, OpacityChoice::Tables];

    pub fn build(self) -> Box<dyn Opacity> {
        match self {
            OpacityChoice::Analytic => Box::new(opacity::AnalyticOpacity),
            OpacityChoice::Tables => Box::new(opacity_table::TabulatedOpacity::default()),
        }
    }

    pub fn key(self) -> &'static str {
        match self {
            OpacityChoice::Analytic => "analytic",
            OpacityChoice::Tables => "tables",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            OpacityChoice::Analytic => "analytic (Kramers + H⁻ + e⁻ scattering)",
            OpacityChoice::Tables => "OPAL + Ferguson tables, conduction (GN93 mixture)",
        }
    }

    pub fn from_key(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|c| c.key() == s)
    }
}

/// Atmosphere (outer boundary condition).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum AtmosphereChoice {
    /// Grey Eddington photosphere with one κ.
    #[default]
    Grey,
    /// Integrated grey atmosphere with convection (plans 3.1, 3.2).
    IntegratedGrey,
    /// Integrated atmosphere with the Krishna Swamy T(τ) and convection (plan 3.3).
    KrishnaSwamy,
}

impl AtmosphereChoice {
    pub const ALL: [AtmosphereChoice; 3] =
        [AtmosphereChoice::Grey, AtmosphereChoice::IntegratedGrey, AtmosphereChoice::KrishnaSwamy];

    pub fn build(self) -> Atmosphere {
        match self {
            AtmosphereChoice::Grey => Atmosphere::GreyClosedForm,
            AtmosphereChoice::IntegratedGrey => {
                Atmosphere::Integrated(IntegratedAtmosphere::new(TTau::Eddington, true))
            }
            AtmosphereChoice::KrishnaSwamy => {
                Atmosphere::Integrated(IntegratedAtmosphere::new(TTau::KrishnaSwamy, true))
            }
        }
    }

    pub fn key(self) -> &'static str {
        match self {
            AtmosphereChoice::Grey => "grey",
            AtmosphereChoice::IntegratedGrey => "integrated",
            AtmosphereChoice::KrishnaSwamy => "krishna-swamy",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            AtmosphereChoice::Grey => "grey Eddington, one κ (τ = 2/3)",
            AtmosphereChoice::IntegratedGrey => "integrated grey, with convection",
            AtmosphereChoice::KrishnaSwamy => "integrated Krishna Swamy T(τ), with convection",
        }
    }

    pub fn from_key(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|c| c.key() == s)
    }
}

/// The selectable parts of the physics.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhysicsOptions {
    #[serde(default)]
    pub eos: EosChoice,
    #[serde(default)]
    pub opacity: OpacityChoice,
    #[serde(default)]
    pub atmosphere: AtmosphereChoice,
    /// Thermal-neutrino losses (plan 9.6), off by default.
    #[serde(default)]
    pub neutrinos: bool,
}

impl PhysicsOptions {
    /// The analytic physics (the default).
    pub fn analytic() -> Self {
        Self::default()
    }

    /// Every upgrade of stage 4 on: degenerate, ionising EOS with pressure
    /// ionisation and H₂, opacity tables, Krishna Swamy atmosphere.
    pub fn all_upgrades() -> Self {
        Self {
            eos: EosChoice::Full,
            opacity: OpacityChoice::Tables,
            atmosphere: AtmosphereChoice::KrishnaSwamy,
            neutrinos: false,
        }
    }

    /// The red-giant physics of stage 5: every upgrade of stage 4 (the opacity
    /// tables include electron conduction) plus thermal neutrinos. With it,
    /// evolution runs follow a degenerate helium core up to helium ignition.
    pub fn red_giant() -> Self {
        Self { neutrinos: true, ..Self::all_upgrades() }
    }

    /// The physics for runs past the main sequence (plan P.18): the red-giant
    /// physics with the Coulomb corrections of the ions in the EOS (plan P.2).
    /// To be used with [`crate::EvolutionOptions::post_main_sequence`], which
    /// adds the network, the energy form of ε_grav and predictive mixing.
    pub fn post_main_sequence() -> Self {
        Self { eos: EosChoice::FullCoulomb, ..Self::red_giant() }
    }

    /// Whether these options use the (expensive) Fermi–Dirac EOS.
    pub fn is_expensive(&self) -> bool {
        self.eos.is_fermi_dirac()
    }
}
