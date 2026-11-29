//! Cold point coupled driver. Binary64 backward Euler with empirical adaptivity;
//! neither an inherited FT03 certificate nor a continuum proof.
use crate::axbi_background::{
    isotropic_initial_radiation_moments, AxbiBackground, BackgroundFamily, Cosmology,
};
use crate::axbi_covariant_transport::{CovariantTransport, PhotonState, PreparedAbsorption, HeiiPools, ActiveBands, FourBands};
use crate::axbi_parallel::OrderedWorkerPool;
use crate::axbi_rates::AxbiProvider;
use crate::axbi_sources::AxbiSource;
use crate::igm_background::{FlatFlrwBackground, FlatFlrwConfig};
use crate::igm_state::{w_erg_per_h_to_ev, w_ev_per_h_to_erg, IgmGasState};
use crate::igm_thermal::IgmPointRhs;
use crate::{ForwardError, GeometrySnapshot, HHeModel};
use std::{
    fs,
    io::{BufWriter, Write},
    path::Path,
    sync::{
        atomic::{AtomicUsize, Ordering},
        Arc,
    },
    time::Instant,
};
fn err(s: &'static str) -> ForwardError {
    ForwardError::InvalidInput(s)
}
fn ioerr(_: std::io::Error) -> ForwardError {
    err("AXBI_DRIVER_IO")
}
fn f(x: f64) -> Result<f64, ForwardError> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(err("AXBI_DRIVER_NONFINITE"))
    }
}
#[derive(Clone, Debug)]
pub struct DriverConfig {
    pub q_ref: f64,
    pub ff_balance_mode:u8,
    pub same_h: bool,
    pub end_zbar: f64,
    pub escape_fraction: f64,
    pub initial_x_hii: f64,
    pub initial_state_id: String,
    pub initial_temperature_k: f64,
    pub energy_subdivisions: usize,
    /// Fixed reference-energy finite-volume cells, independent of source quadrature.
    pub transport_cells: usize,
    /// Persistent per-cell prepare workers; temporal/Newton ordering is serial.
    pub transport_threads: usize,
    /// Opt-in independent Jacobian columns on the same persistent worker pool.
    pub parallel_jacobian_columns: bool,
    /// FLRW-only passive compartment below the HI fit cutoff; explicit variant.
    pub inactive_hi_split: bool,
    /// Opt-in HeII active subcells; primary arrays are below the edge.
    pub heii_split: bool,
    pub hei_split: bool,
    pub reactive_hi: bool,
    pub reactive_extra_high_cells:usize,
    /// Opt-in frozen-opacity exact continuous source/absorption subflow.
    pub continuous_birth: bool,
    pub nonmonotone_search: bool,
    pub flrw_two_ordinate:bool,
    pub n_mu: usize,
    /// Fixed positive reference-angle quadrature map (1 = legacy Gauss).
    pub angular_map_ratio:f64,
    pub background_panels: usize,
    pub local_target: f64,
    /// Optional absolute whole-interval budget in eV/H; zero keeps legacy.
    pub energy_budget_ev_per_h: f64,
    /// Fraction assigned by the immutable accepted-step cap (two retained halves).
    pub energy_budget_count_fraction: f64,
    pub energy_budget_count_cap: usize,
    /// Reserve the remaining portion for nonchemical ledger roundoff.
    pub energy_budget_chemical_fraction: f64,
    pub initial_dln_a: f64,
    pub max_steps: usize,
    pub max_attempts: usize,
    pub max_rhs: usize,
    pub max_wall_s: f64,
    pub spectra_every_accepted: usize,
    /// Explicit per-stage total output allocation; physical controls unchanged.
    pub output_budget_mib: usize,
}
impl DriverConfig {
    /// Exact choices frozen in SCENARIO_LOCK; callers select explicit variants.
    pub fn baseline() -> Self {
        Self {
            q_ref: 0.0,
            ff_balance_mode:0,
            same_h: false,
            end_zbar: 4.0,
            escape_fraction: 0.2,
            initial_x_hii: 2e-4,
            initial_state_id: "AX01_CONDITIONAL".into(),
            initial_temperature_k: 2.7255 * 21.0_f64.powi(2)
                / (150.0 * (0.0224_f64 / 0.023).powf(0.4)),
            energy_subdivisions: 16,
            transport_cells: 128,
            transport_threads: 1,
            parallel_jacobian_columns: false,
            inactive_hi_split: false,
            heii_split:false,
            hei_split:false,
            reactive_hi:false,
            reactive_extra_high_cells:0,
            continuous_birth:false,
            nonmonotone_search:false,
            flrw_two_ordinate:false,
            n_mu: 8,
            angular_map_ratio:1.,
            background_panels: 4096,
            local_target: 1e-5,
            energy_budget_ev_per_h: 0.,
            energy_budget_count_fraction: 0.,
            energy_budget_count_cap: 0,
            energy_budget_chemical_fraction: 1.,
            initial_dln_a: 1e-4,
            max_steps: 10000,
            max_attempts: 30000,
            max_rhs: 2000000,
            max_wall_s: 1200.0,
            spectra_every_accepted: 60,
            output_budget_mib: 256,
        }
    }
    pub fn read(text: &str) -> Result<Self, ForwardError> {
        let mut c = Self::baseline();
        for line in text
            .lines()
            .filter(|s| !s.trim().is_empty() && !s.starts_with('#'))
        {
            let (k, v) = line.split_once('=').ok_or(err("AXBI_CONFIG_FORMAT"))?;
            macro_rules! number {
                ($field:ident) => {
                    c.$field = v.parse().map_err(|_| err("AXBI_CONFIG_VALUE"))?
                };
            }
            match k.trim() {
                "q_ref" => number!(q_ref),
                "ff_balance_mode" => number!(ff_balance_mode),
                "same_h" => {
                    c.same_h = match v.trim() {
                        "true" => true,
                        "false" => false,
                        _ => return Err(err("AXBI_CONFIG_VALUE")),
                    }
                }
                "end_zbar" => number!(end_zbar),
                "escape_fraction" => number!(escape_fraction),
                "initial_x_hii" => number!(initial_x_hii),
                "initial_state_id" => c.initial_state_id=v.trim().to_owned(),
                "initial_temperature_k" => number!(initial_temperature_k),
                "energy_subdivisions" => number!(energy_subdivisions),
                "transport_cells" => number!(transport_cells),
                "transport_threads" => number!(transport_threads),
                "parallel_jacobian_columns" => {
                    c.parallel_jacobian_columns = match v.trim() {
                        "true" => true,
                        "false" => false,
                        _ => return Err(err("AXBI_CONFIG_VALUE")),
                    }
                }
                "flrw_two_ordinate" => c.flrw_two_ordinate=match v.trim(){"true"=>true,"false"=>false,_=>return Err(err("AXBI_CONFIG_VALUE"))},
                "nonmonotone_search" => c.nonmonotone_search=match v.trim(){"true"=>true,"false"=>false,_=>return Err(err("AXBI_CONFIG_VALUE"))},
                "continuous_birth" => c.continuous_birth=match v.trim(){"true"=>true,"false"=>false,_=>return Err(err("AXBI_CONFIG_VALUE"))},
                "reactive_extra_high_cells" => number!(reactive_extra_high_cells),
                "reactive_hi" => c.reactive_hi=match v.trim(){"true"=>true,"false"=>false,_=>return Err(err("AXBI_CONFIG_VALUE"))},
                "hei_split" => c.hei_split=match v.trim(){"true"=>true,"false"=>false,_=>return Err(err("AXBI_CONFIG_VALUE"))},
                "heii_split" => c.heii_split=match v.trim(){"true"=>true,"false"=>false,_=>return Err(err("AXBI_CONFIG_VALUE"))},
                "inactive_hi_split" => {
                    c.inactive_hi_split = match v.trim() {
                        "true" => true,
                        "false" => false,
                        _ => return Err(err("AXBI_CONFIG_VALUE")),
                    }
                }
                "n_mu" => number!(n_mu),
                "angular_map_ratio" => number!(angular_map_ratio),
                "background_panels" => number!(background_panels),
                "local_target" => number!(local_target),
                "energy_budget_ev_per_h" => number!(energy_budget_ev_per_h),
                "energy_budget_count_fraction" => number!(energy_budget_count_fraction),
                "energy_budget_count_cap" => number!(energy_budget_count_cap),
                "energy_budget_chemical_fraction" => number!(energy_budget_chemical_fraction),
                "initial_dln_a" => number!(initial_dln_a),
                "max_steps" => number!(max_steps),
                "max_attempts" => number!(max_attempts),
                "max_rhs" => number!(max_rhs),
                "max_wall_s" => number!(max_wall_s),
                "spectra_every_accepted" => number!(spectra_every_accepted),
                "output_budget_mib" => number!(output_budget_mib),
                _ => return Err(err("AXBI_CONFIG_KEY")),
            }
        }
        c.validate()?;
        Ok(c)
    }
    pub fn scientific_output_budget_bytes(&self) -> Result<u64, ForwardError> {
        match self.output_budget_mib {
            256 => Ok(224 * 1024 * 1024),
            2048 => Ok(1920 * 1024 * 1024),
            4096 => Ok(3968 * 1024 * 1024),
            12288 => Ok(12160 * 1024 * 1024),
            _ => Err(err("AXBI_OUTPUT_ALLOCATION")),
        }
    }
    pub fn launcher_reserve_bytes(&self) -> Result<u64, ForwardError> {
        match self.output_budget_mib {
            256 => Ok(32 * 1024 * 1024),
            2048 => Ok(128 * 1024 * 1024),
            4096 => Ok(128 * 1024 * 1024),
            12288 => Ok(128 * 1024 * 1024),
            _ => Err(err("AXBI_OUTPUT_ALLOCATION")),
        }
    }
    fn validate(&self) -> Result<(), ForwardError> {
        if (self.flrw_two_ordinate&&self.q_ref!=0.)||(self.nonmonotone_search&&!self.continuous_birth)||self.initial_state_id.is_empty() || self.initial_state_id.len()>160 || !self.initial_state_id.bytes().all(|b| b.is_ascii_alphanumeric() || b==b'_' || b==b'-')
            || ![256, 2048, 4096, 12288].contains(&self.output_budget_mib)
            || (self.reactive_hi && (!self.hei_split || !self.heii_split || self.inactive_hi_split))
            || (self.hei_split && (!self.heii_split || (!self.inactive_hi_split && !self.reactive_hi)))
            || (self.heii_split && ((!self.reactive_hi && self.q_ref!=0.) || !self.continuous_birth || !self.nonmonotone_search))
            || !self.angular_map_ratio.is_finite() || !(0.25..=4.).contains(&self.angular_map_ratio)
            || (self.angular_map_ratio!=1. && (!self.reactive_hi || self.flrw_two_ordinate))
            || (self.inactive_hi_split && self.q_ref != 0.0)
            || !(1..=64).contains(&self.transport_threads)
            || self.reactive_extra_high_cells>1024-self.transport_cells.min(1024)
            || (self.reactive_extra_high_cells>0 && !self.reactive_hi)
            || !(8..=1024).contains(&self.transport_cells)
            || self.spectra_every_accepted == 0
            || !self.q_ref.is_finite()
            || !self.end_zbar.is_finite()
            || !(4.0..20.0).contains(&self.end_zbar)
            || !self.initial_x_hii.is_finite()
            || !(0.0..=1.0).contains(&self.initial_x_hii)
            || !self.energy_budget_ev_per_h.is_finite()
            || !(0.0..=1e-8).contains(&self.energy_budget_ev_per_h)
            || !self.energy_budget_count_fraction.is_finite()
            || !(0.0..=1.).contains(&self.energy_budget_count_fraction)
            || (self.energy_budget_count_fraction>0. && (self.energy_budget_count_cap==0 || self.max_steps>self.energy_budget_count_cap))
            || !self.energy_budget_chemical_fraction.is_finite()
            || !(0.<self.energy_budget_chemical_fraction && self.energy_budget_chemical_fraction<=1.)
            || !self.local_target.is_finite()
            || self.local_target <= 0.0
            || self.local_target >= 2e-4
            || !self.initial_dln_a.is_finite()
            || !(1e-10..=0.005).contains(&self.initial_dln_a)
            || self.max_steps == 0
            || self.max_attempts == 0
            || self.max_rhs == 0
            || !self.max_wall_s.is_finite()
            || self.max_wall_s <= 0.0
        {
            return Err(err("AXBI_CONFIG_DOMAIN"));
        }
        Ok(())
    }
}
#[derive(Clone, Debug, Default)]
pub struct Ledgers {
    pub source_n: f64,
    pub source_u: f64,
    pub absorbed_n: f64,
    pub escaped_u: f64,
    pub boundary_n: f64,
    pub boundary_u: f64,
    pub thermal_work: f64,
    pub photon_work: f64,
    pub cmb_input: f64,
    pub rr_events: [f64; 3],
    pub ci_events: [f64; 3],
    pub photo_events: [f64; 3],
    pub dr_events: f64,
    pub ci_floor_events: [f64; 3],
    pub ce_cap_ev: f64,
    pub excluded_dr_ev: f64,
}
#[derive(Clone, Debug)]
pub struct DriverState {
    pub a: f64,
    pub gas: IgmGasState,
    /// Photon count per H; all four arrays together form the physical state.
    pub photons: Vec<f64>,
    pub photon_energy_ref: Vec<f64>,
    pub photon_support_lo: Vec<f64>,
    pub photon_support_hi: Vec<f64>,
    pub heii_above: Option<PhotonState>,
    pub hei_middle: Option<PhotonState>,
    pub hi_below: Option<PhotonState>,
    /// Passive photons retain their original q cell and both moments.
    pub photon_inactive_number: Vec<f64>,
    pub photon_inactive_energy_ref: Vec<f64>,
    pub ledgers: Ledgers,
    /// General-mode accepted integrated radiative channel energies (eV/H).
    pub cooling_ev:[f64;8],
    /// Free-free emitted-energy-weighted temperature (eV K/H).
    pub ff_temp_ev_k:f64,
    pub ff_abs_ev:f64,
    pub ff_spectrum:Option<crate::spectral_ff::SpectralFf>,

    pub next_dln_a: f64,
    pub accepted: usize,
    pub attempts: usize,
    /// Adaptive full-versus-two-half comparisons, distinct from trial starts.
    pub comparisons: usize,
    pub rejects: usize,
    pub consecutive_rejects: usize,
    pub rhs_evaluations: usize,
    pub max_newton_residual: f64,
    pub last_error: f64,
    pub wall_elapsed_s: f64,
}

#[derive(Clone)]
struct StageStocks { primary:PhotonState, above:Option<PhotonState>, middle:Option<PhotonState>, ff:Option<crate::spectral_ff::SpectralFf> }
/// Immutable inputs shared by leaf residual evaluations. This context has no
/// worker-pool handle and cannot submit nested work or mutate the stage state.
#[derive(Clone)]
struct ResidualContext {
    gas: IgmGasState,
    a: f64,
    n_h0_cm3: f64,
    n_he0_cm3: f64,
    cells: usize,
    ff_balance_mode:u8,
    ff_spectrum:Option<crate::spectral_ff::SpectralFf>,
    prepared: Arc<PreparedAbsorption>,
    birth:Option<Arc<PreparedAbsorption>>,
    prepared_above:Option<Arc<PreparedAbsorption>>,
    birth_above:Option<Arc<PreparedAbsorption>>,
    prepared_middle:Option<Arc<PreparedAbsorption>>,
    birth_middle:Option<Arc<PreparedAbsorption>>,
}
impl ResidualContext {
    fn evaluate(
        &self,
        unknown: [f64; 4],
        dt: f64,
    ) -> Result<([f64; 4], StageStocks, IgmPointRhs), ForwardError> {
        let gas = IgmGasState::new(
            [unknown[0], unknown[1], unknown[2]],
            w_ev_per_h_to_erg(unknown[3])?,
        )?;
        let nh = self.n_h0_cm3 / self.a.powi(3);
        let nhe = self.n_he0_cm3 / self.a.powi(3);
        let [x, y, z] = gas.fractions;
        let absorbers = [nh * (1.0 - x), nhe * (1.0 - y - z), nhe * y];
        let c = HHeModel::controlled_fixture();
        let absorption = if let Some(b)=&self.birth{
            self.prepared.evaluate_continuous_birth(b,absorbers,nh,dt)?
        }else{
            self.prepared.evaluate_for_cell_count(self.cells, absorbers, nh, dt)?
        };
        let mut photo = absorption.photo;
        let above=if let Some(p)=&self.prepared_above{
            let a=if let Some(b)=&self.birth_above{p.evaluate_continuous_birth(b,absorbers,nh,dt)?}
                else{p.evaluate_for_cell_count(self.cells,absorbers,nh,dt)?};
            for k in 0..3{photo.gamma_s[k]+=a.photo.gamma_s[k];photo.heat_erg_per_absorber_s[k]+=a.photo.heat_erg_per_absorber_s[k];}
            Some(a.state)
        }else{None};
        let middle=if let Some(p)=&self.prepared_middle{
            let a=if let Some(b)=&self.birth_middle{p.evaluate_continuous_birth(b,absorbers,nh,dt)?}
                else{p.evaluate_for_cell_count(self.cells,absorbers,nh,dt)?};
            for k in 0..3{photo.gamma_s[k]+=a.photo.gamma_s[k];photo.heat_erg_per_absorber_s[k]+=a.photo.heat_erg_per_absorber_s[k];}
            Some(a.state)
        }else{None};
        let mut stocks=StageStocks{primary:absorption.state,above,middle,ff:None};
        let mut point = AxbiProvider.point(&gas, nh, nhe, 0.0, 2.7255 / self.a, photo)?;
        if self.ff_balance_mode==3{
            let mut sp=self.ff_spectrum.clone().ok_or(err("GENERAL_FF_STATE"))?;
            let eos=gas.eos(nh,nhe)?;let ion=nh*x+nhe*y+4.*nhe*z;
            let frac=if ion>0.{4.*nhe*z/ion}else{0.};
            let tc=2.7255/self.a;let bb=crate::spectral_ff::blackbody_per_h(tc,nh)?;
            // C3J SHADOW ONLY: signed spectral Compton in same candidate as chemistry and FF.
            let clock=8.617333262145e-5*eos.temperature_k/510998.9499961642*299792458.*6.6524587051e-29*eos.electron_density_cm3*1e6*dt;
            let c1=sp.advance_compton(eos.temperature_k/tc,clock/2.,bb)?;
            let q=sp.advance(eos.temperature_k,tc,frac,point.rhs.freefree_thermal_sink_erg_cm3_s*dt/(nh*c.ev_erg),bb,false)?;
            let c2=sp.advance_compton(eos.temperature_k/tc,clock/2.,bb)?;
            let new_heat=-(c1+c2)*nh*c.ev_erg/dt;
            let change=new_heat-point.rhs.cmb_to_gas_erg_cm3_s;
            point.rhs.cmb_to_gas_erg_cm3_s=new_heat;
            point.rhs.thermal_micro_erg_cm3_s+=change;
            point.rhs.w_dt_erg_per_h_s+=change/nh;
            point.rhs.temperature_dt_k_s+=2.*change/(3.*c.kb_erg_k*(nh+nhe+eos.electron_density_cm3));

            point.rhs.apply_ff_exchange(&gas,nh,nhe,dt,q)?;
            stocks.ff=Some(sp);
        }else{point.rhs.add_ff_absorption(&gas,nh,nhe,2.7255/self.a,self.ff_balance_mode)?;}
        let mut residual = [0.0; 4];
        for i in 0..3 {
            residual[i] = unknown[i] - self.gas.fractions[i] - dt * point.rhs.fraction_dt[i];
        }
        residual[3] = unknown[3]
            - w_erg_per_h_to_ev(self.gas.w_erg_per_h)?
            - dt * point.rhs.w_dt_erg_per_h_s / c.ev_erg;
        for &r in &residual {
            f(r)?;
        }
        Ok((residual, stocks, point.rhs))
    }
}

/// Jacobian scheduling seam used by the driver and focused injected controls.
/// Workers evaluate at most one column each, with its original +/- fallback.
/// Every started residual is charged, including discarded speculative results.
#[doc(hidden)]
pub fn jacobian_columns<F>(
    pool: &OrderedWorkerPool,
    parallel: bool,
    x: [f64; 4],
    residual: [f64; 4],
    counter: &mut usize,
    max_rhs: usize,
    evaluate: F,
) -> Result<[[f64; 4]; 4], ForwardError>
where
    F: Fn([f64; 4]) -> Result<[f64; 4], ForwardError> + Send + Sync + 'static,
{
    let use_parallel =
        parallel && pool.width() > 1 && max_rhs.checked_sub(*counter).is_some_and(|n| n >= 8);
    let charged = Arc::new(AtomicUsize::new(*counter));
    let worker_charged = Arc::clone(&charged);
    let column = move |j: usize| {
        let call = |unknown| {
            worker_charged
                .fetch_update(Ordering::Relaxed, Ordering::Relaxed, |n| {
                    if n < max_rhs {
                        Some(n + 1)
                    } else {
                        None
                    }
                })
                .map_err(|_| err("AXBI_RHS_CAP"))?;
            evaluate(unknown)
        };
        let delta = 1e-7 * x[j].abs().max(if j == 3 { 1e-6 } else { 1e-4 });
        let mut xp = x;
        xp[j] += delta;
        let (rp, sign) = match call(xp) {
            Ok(r) => (r, 1.0),
            Err(_) => {
                xp = x;
                xp[j] -= delta;
                (call(xp)?, -1.0)
            }
        };
        Ok(std::array::from_fn::<_, 4, _>(|i| {
            (rp[i] - residual[i]) / (sign * delta)
        }))
    };
    let columns = if use_parallel {
        pool.map_ordered(4, column)
    } else {
        // Preserve serial j order, early failure and cap behavior near budget.
        (0..4).map(column).collect::<Result<Vec<_>, _>>()
    };
    // Merge before propagating any numerical or worker error.
    *counter = charged.load(Ordering::Relaxed);
    let columns = columns?;
    let mut jac = [[0.0; 4]; 4];
    for j in 0..4 {
        for i in 0..4 {
            jac[i][j] = columns[j][i];
        }
    }
    Ok(jac)
}

#[derive(Clone, Debug)]
pub struct Driver {
    pub config: DriverConfig,
    pub background: AxbiBackground,
    pub source: AxbiSource,
    pub energies: Vec<f64>,
    pub n_h0_cm3: f64,
    pub n_he0_cm3: f64,
    pub transport: CovariantTransport,
    initial_energy: f64,
}
/// Distinguish finite spectrum shape error from reaction observables.
#[derive(Clone,Debug)]
pub struct ErrorComponents {
    pub gas:[f64;4],pub shape_n:f64,pub shape_u:f64,
    pub pool_n:f64,pub pool_u:f64,pub gamma:[f64;3],pub heat:[f64;3],
}
impl ErrorComponents{
    /// Stable diagnostic order: four gas, shape N/U, pool N/U, three gamma, three heat.
    pub fn ordered_values(&self)->[f64;14]{
        [self.gas[0],self.gas[1],self.gas[2],self.gas[3],self.shape_n,self.shape_u,self.pool_n,self.pool_u,self.gamma[0],self.gamma[1],self.gamma[2],self.heat[0],self.heat[1],self.heat[2]]
    }
    pub fn legacy_metric(&self)->f64{self.gas.into_iter().fold(0.,f64::max).max(self.shape_n).max(self.shape_u)}
    pub fn rate_metric(&self)->f64{self.gas.into_iter().chain(self.gamma).chain(self.heat).fold(0.,f64::max).max(self.pool_n).max(self.pool_u)}
}
pub struct StepProbe{pub full:DriverState,pub half:DriverState,pub components:ErrorComponents,pub rhs:usize}
impl Driver {
    /// C4C research-only: rebase the initial energy after a fresh admissible gas perturbation.
    pub fn c4c_rebase_initial(&mut self,s:&DriverState)->Result<(),ForwardError>{
        if s.accepted!=0 || s.a!=1./21. || s.ledgers.source_n!=0. || s.ledgers.source_u!=0. || self.photon_inventory(s)!=(0.,0.){return Err(err("C4C_INITIAL_REBASE_DOMAIN"))}
        self.initial_energy=self.total_energy(s)?;
        self.validate(s,1e-8)
    }
    pub fn new(config: DriverConfig) -> Result<(Self, DriverState), ForwardError> {
        config.validate()?;
        let h0 = 67.4 * 1e5 / 3.0856775814913673e24;
        let a_ref = 1.0_f64 / 21.0;
        let a_end = 1.0 / (1.0 + config.end_zbar);
        let flat = FlatFlrwBackground::new(FlatFlrwConfig {
            h0_per_s: h0,
            omega_r: 9.2e-5,
            omega_m: 0.315,
            omega_b: 0.0224 / 0.674_f64.powi(2),
            omega_lambda: 1.0 - 0.315 - 9.2e-5,
            helium_mass_fraction: 0.2454,
            tcmb0_k: 2.7255,
            ln_a_min: a_ref.ln(),
            ln_a_max: a_end.ln(),
            parameter_source: "AX01_SCENARIO_LOCK".into(),
        })?;
        let n_h0 = flat.n_h_comoving_cm3();
        let f_he = 0.2454 / (4.0 * (1.0 - 0.2454));
        let n_he0 = n_h0 * f_he;
        let bg = AxbiBackground::new(
            Cosmology {
                h0_per_s: h0,
                omega_m: 0.315,
                omega_r: 9.2e-5,
                omega_lambda: 1.0 - 0.315 - 9.2e-5,
            },
            a_ref,
            a_end,
            0.0,
            config.q_ref,
            if config.same_h {
                BackgroundFamily::SameHDiagnostic
            } else {
                BackgroundFamily::PhysicalDensityFixed
            },
            config.background_panels,
        )?;
        let mut source = AxbiSource::new(
            n_h0,
            config.escape_fraction,
            config.energy_subdivisions,
            config.n_mu,
        )?;
        // Fixed change of reference angular variable. No ray is moved during
        // the solve, so old ray-major transport and V7 ledger are unchanged.
        if config.angular_map_ratio!=1.{
            let r=config.angular_map_ratio;
            for v in &mut source.angular_cells{
                let x=v.mu;let d=(1.-x*x+r*r*x*x).sqrt();
                v.mu=r*x/d;v.count_fraction*=r/d.powi(3);
            }
        }
        // Exactly isotropic geometry, empty initial UV, isotropic source.
        // Two equal ordinates integrate all rank <=2 angular moments exactly.
        // Not a generic reduced angular quadrature or anisotropic solver.
        if config.flrw_two_ordinate{
            use crate::axbi_sources::AngularCell;
            let mu=1./3_f64.sqrt();
            source.angular_cells=vec![AngularCell{mu:-mu,count_fraction:0.5},AngularCell{mu,count_fraction:0.5}];
        }
        let reference = bg.point_at_scale(a_ref)?.geometry()?;
        let qmin=if config.reactive_hi{6.8}else{13.6};
        let transport =
            CovariantTransport::new(&source, reference, config.transport_cells, qmin, 512.0)?
                .extend_high_cells(config.reactive_extra_high_cells)?
                .with_threads(config.transport_threads)?;
        let energies = (0..transport.n_energy())
            .map(|i| {
                qmin * (512.0_f64 / qmin).powf((i as f64 + 0.5) / config.transport_cells as f64)
            })
            .collect::<Vec<_>>();
        let gas = IgmGasState::from_temperature(
            [config.initial_x_hii, 0.0, 0.0],
            n_h0 / a_ref.powi(3),
            n_he0 / a_ref.powi(3),
            config.initial_temperature_k,
        )?;
        let photon_state = transport.empty_state();
        let state = DriverState {
            a: a_ref,
            gas,
            photons: photon_state.number,
            photon_energy_ref: photon_state.energy_ref,
            photon_support_lo: photon_state.support_lo,
            photon_support_hi: photon_state.support_hi,
            heii_above:if config.heii_split{Some(transport.empty_state())}else{None},
            hei_middle:if config.hei_split{Some(transport.empty_state())}else{None},
            hi_below:if config.reactive_hi{Some(transport.empty_state())}else{None},
            photon_inactive_number: vec![0.0; transport.cell_count()],
            photon_inactive_energy_ref: vec![0.0; transport.cell_count()],
            ledgers: Ledgers::default(),
            cooling_ev:[0.;8],ff_temp_ev_k:0.,ff_abs_ev:0.,ff_spectrum:None,
            next_dln_a: config.initial_dln_a,
            accepted: 0,
            attempts: 0,
            comparisons: 0,
            rejects: 0,
            consecutive_rejects: 0,
            rhs_evaluations: 0,
            max_newton_residual: 0.0,
            last_error: 0.0,
            wall_elapsed_s: 0.0,
        };
        let mut driver = Self {
            config,
            background: bg,
            source,
            energies,
            n_h0_cm3: n_h0,
            n_he0_cm3: n_he0,
            transport,
            initial_energy: 0.0,
        };
        driver.initial_energy = driver.total_energy(&state)?;
        Ok((driver, state))
    }
    /// Research path: prescribed general coframes and proper clock, original V7
    /// chemistry and spectral owner. Ordinary LRS checkpoints are not compatible.
    pub fn new_general(config:DriverConfig,h:crate::general_history::GeneralHistory)->Result<(Self,DriverState),ForwardError>{
        let interval=h.interval();
        if config.q_ref!=0. || config.angular_map_ratio!=1. || !config.reactive_hi || config.flrw_two_ordinate || interval[0]!=1./21. || interval[1]<1./(1.+config.end_zbar){return Err(err("GENERAL_DRIVER_DOMAIN"))}
        let (mut d,mut s)=Self::new(config)?;
        let n=h.len();let (r,_)=h.rays(s.a)?;
        d.source.angular_cells=r.iter().map(|r|crate::axbi_sources::AngularCell{mu:r.mu,count_fraction:r.angular_weight}).collect();
        let refg=d.background.point_at_scale(s.a)?.geometry()?;
        d.transport=CovariantTransport::new(&d.source,refg,d.config.transport_cells,6.8,512.)?.extend_high_cells(d.config.reactive_extra_high_cells)?.with_threads(d.config.transport_threads)?.with_general_history(h)?;
        let p=d.transport.empty_state();Self::set_photon_state(&mut s,p);
        s.heii_above=Some(d.transport.empty_state());s.hei_middle=Some(d.transport.empty_state());s.hi_below=Some(d.transport.empty_state());
        s.photon_inactive_number=vec![0.;n*d.energies.len()];s.photon_inactive_energy_ref=s.photon_inactive_number.clone();
        if d.config.ff_balance_mode==3{s.ff_spectrum=Some(crate::spectral_ff::SpectralFf::new(1e-10,60.,128)?);}
        d.initial_energy=d.total_energy(&s)?;d.validate(&s,1e-8)?;Ok((d,s))
    }
    pub fn set_general_interval(&mut self,p:Vec<crate::general_history::HistoryPoint>)->Result<(),ForwardError>{self.transport.set_general_interval(p)}
    /// Exact endpoint external step; returns the two-half candidate only if the
    /// existing local metric and all original energy budgets pass. Trial RHS
    /// count is caller-owned so failed coupling attempts are not hidden.
    pub fn external_trial(&self,s:&DriverState,to:f64,counter:&mut usize)->Result<DriverState,ForwardError>{
        self.external_trial_report(s,to,counter).map(|(state,_)|state)
    }
    pub fn external_trial_report(&self,s:&DriverState,to:f64,counter:&mut usize)->Result<(DriverState,ErrorComponents),ForwardError>{
        if self.transport.general_history().is_none() || to<=s.a || to>1./(1.+self.config.end_zbar) || s.accepted>=self.config.max_steps || s.attempts+3>self.config.max_attempts{return Err(err("GENERAL_EXTERNAL_DOMAIN"))}
        let mid=(s.a*to).sqrt();
        let full=self.tentative(s,to,counter)?;
        let first=self.tentative(s,mid,counter)?;
        let mut fine=self.tentative(&first,to,counter)?;
        let comp=self.error_components(&full,&fine)?;
        let metric=comp.legacy_metric().max(comp.rate_metric());
        if metric>=self.config.local_target||metric>=2e-4{return Err(err("GENERAL_EXTERNAL_LOCAL_ERROR"))}
        fine.accepted=s.accepted+1;fine.attempts=s.attempts+3;fine.comparisons=s.comparisons+1;
        fine.rhs_evaluations=*counter;fine.last_error=metric;Ok((fine,comp))
    }
    pub fn c3j_trial_split(&self,s:&DriverState,to:f64,counter:&mut usize)->Result<(DriverState,DriverState,ErrorComponents,[f64;2]),ForwardError>{
        if self.transport.general_history().is_none() || to<=s.a || to>1./(1.+self.config.end_zbar) || s.accepted>=self.config.max_steps || s.attempts+3>self.config.max_attempts{return Err(err("GENERAL_EXTERNAL_DOMAIN"))}
        let mid=(s.a*to).sqrt();
        let full=self.tentative(s,to,counter)?;
        let first=self.tentative(s,mid,counter)?;
        let mut fine=self.tentative(&first,to,counter)?;
        let comp=self.error_components(&full,&fine)?;
        let mut specerr=[0.;2];
        if let (Some(f),Some(g))=(&full.ff_spectrum,&fine.ff_spectrum){
            if f.nodes()!=g.nodes(){return Err(err("C3K_SPECTRAL_GRID"))}
            let x=f.nodes();let dl=(x[1]/x[0]).ln();
            let bb=crate::spectral_ff::blackbody_per_h(2.7255/fine.a,self.n_h0_cm3/fine.a.powi(3))?*15./std::f64::consts::PI.powi(4);
            let mut d=[0.;2];let mut n=[0.;2];let mut m=[0.;2];
            for (i,&v) in x.iter().enumerate(){
                let w=[v.powi(3)*dl,bb*v.powi(4)*dl];
                let a=f.distortion()[i];let b=g.distortion()[i];
                for k in 0..2{d[k]+=w[k]*(a-b).abs();n[k]+=w[k]*a.abs();m[k]+=w[k]*b.abs();}
            }
            specerr=[d[0]/n[0].max(m[0]).max(1e-14),d[1]/n[1].max(m[1]).max(1e-8)];
        }else if full.ff_spectrum.is_some()!=fine.ff_spectrum.is_some(){return Err(err("C3K_SPECTRAL_STATE"))}
        let metric=comp.legacy_metric().max(comp.rate_metric()).max(specerr[0]).max(specerr[1]);
        if metric>=self.config.local_target||metric>=2e-4{return Err(err("GENERAL_EXTERNAL_LOCAL_ERROR"))}
        fine.accepted=s.accepted+1;fine.attempts=s.attempts+3;fine.comparisons=s.comparisons+1;
        fine.rhs_evaluations=*counter;fine.last_error=metric;Ok((first,fine,comp,specerr))
    }
    pub fn c3p_trial_split(&self,s:&DriverState,to:f64,counter:&mut usize)->Result<(DriverState,DriverState,DriverState,ErrorComponents,[f64;2]),ForwardError>{
        if self.transport.general_history().is_none() || to<=s.a || to>1./(1.+self.config.end_zbar) || s.accepted>=self.config.max_steps || s.attempts+3>self.config.max_attempts{return Err(err("GENERAL_EXTERNAL_DOMAIN"))}
        let mid=(s.a*to).sqrt();
        eprintln!("C4W_TRIAL,full");let full=self.tentative(s,to,counter)?;
        eprintln!("C4W_TRIAL,first");let first=self.tentative(s,mid,counter)?;
        eprintln!("C4W_TRIAL,fine");let mut fine=self.tentative(&first,to,counter)?;
        let comp=self.error_components(&full,&fine)?;
        let mut specerr=[0.;2];
        if let (Some(f),Some(g))=(&full.ff_spectrum,&fine.ff_spectrum){
            if f.nodes()!=g.nodes(){return Err(err("C3K_SPECTRAL_GRID"))}
            let x=f.nodes();let dl=(x[1]/x[0]).ln();
            let bb=crate::spectral_ff::blackbody_per_h(2.7255/fine.a,self.n_h0_cm3/fine.a.powi(3))?*15./std::f64::consts::PI.powi(4);
            let mut d=[0.;2];let mut n=[0.;2];let mut m=[0.;2];
            for (i,&v) in x.iter().enumerate(){
                let w=[v.powi(3)*dl,bb*v.powi(4)*dl];
                let a=f.distortion()[i];let b=g.distortion()[i];
                for k in 0..2{d[k]+=w[k]*(a-b).abs();n[k]+=w[k]*a.abs();m[k]+=w[k]*b.abs();}
            }
            specerr=[d[0]/n[0].max(m[0]).max(1e-14),d[1]/n[1].max(m[1]).max(1e-8)];
        }else if full.ff_spectrum.is_some()!=fine.ff_spectrum.is_some(){return Err(err("C3K_SPECTRAL_STATE"))}
        let metric=comp.legacy_metric().max(comp.rate_metric()).max(specerr[0]).max(specerr[1]);
        if metric>=self.config.local_target||metric>=2e-4{return Err(err("GENERAL_EXTERNAL_LOCAL_ERROR"))}
        fine.accepted=s.accepted+1;fine.attempts=s.attempts+3;fine.comparisons=s.comparisons+1;
        fine.rhs_evaluations=*counter;fine.last_error=metric;Ok((full,first,fine,comp,specerr))
    }
    pub fn ff_spectral_energy(&self,s:&DriverState)->Result<f64,ForwardError>{
        match &s.ff_spectrum{Some(p)=>p.energy(crate::spectral_ff::blackbody_per_h(2.7255/s.a,self.n_h0_cm3/s.a.powi(3))?),None=>Ok(0.)}
    }
    pub fn gas_energy_components(&self,s:&DriverState)->Result<[f64;2],ForwardError>{
        Ok([w_erg_per_h_to_ev(s.gas.w_erg_per_h)?,self.binding(&s.gas)])
    }
    pub fn general_moments(&self,s:&DriverState)->Result<crate::general_angular::RadiationMoments,ForwardError>{
        let h=self.transport.general_history().ok_or(err("GENERAL_DRIVER_MODE"))?;
        let ne=self.energies.len();let mut u=vec![0.;h.len()];
        for (j,x) in u.iter_mut().enumerate(){for k in j*ne..(j+1)*ne{
            *x+=s.photon_energy_ref[k]+s.photon_inactive_energy_ref[k]+s.heii_above.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hei_middle.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hi_below.as_ref().map_or(0.,|p|p.energy_ref[k]);
        }}
        h.moments(s.a,&u)
    }
    fn photon_state(&self, state: &DriverState) -> PhotonState {
        PhotonState {
            number: state.photons.clone(),
            energy_ref: state.photon_energy_ref.clone(),
            support_lo: state.photon_support_lo.clone(),
            support_hi: state.photon_support_hi.clone(),
        }
    }
    fn set_photon_state(state: &mut DriverState, photons: PhotonState) {
        state.photons = photons.number;
        state.photon_energy_ref = photons.energy_ref;
        state.photon_support_lo = photons.support_lo;
        state.photon_support_hi = photons.support_hi;
    }
    /// Exact axial extrema for the physical-density-fixed LRS branch, up to
    /// bisection and the existing background quadrature. Directional energy
    /// scale is between the two axial scales; |s/H| decreases in expansion.
    pub fn required_source_q_bounds(&self)->Result<[f64;2],ForwardError>{
        if self.transport.general_history().is_some(){return Err(err("GENERAL_HISTORY_ENVELOPE_UNSUPPORTED"));}
        if self.config.same_h{return Err(err("AXBI_SOURCE_ENVELOPE_SAME_H_UNSUPPORTED"))}
        let a0=1./21.;let a1=1./(1.+self.config.end_zbar);
        let g0=self.background.point_at_scale(a0)?.geometry()?;
        let g1=self.background.point_at_scale(a1)?.geometry()?;
        let mut min:f64=1.;let mut max:f64=1.;
        for k in 0..3{
            let r=g0.scale_factors[k]/g1.scale_factors[k];min=min.min(r);max=max.max(r);
            if g0.hubble_per_s[k]<0. && g1.hubble_per_s[k]>0.{
                let(mut l,mut h)=(a0,a1);
                for _ in 0..64{
                    let m=(l*h).sqrt();if m==l||m==h{break}
                    if self.background.point_at_scale(m)?.geometry()?.hubble_per_s[k]<0.{l=m}else{h=m}
                }
                let g=self.background.point_at_scale((l*h).sqrt())?.geometry()?;
                max=max.max(g0.scale_factors[k]/g.scale_factors[k]);
            }
        }
        Ok([13.6/max,100./min])
    }
    fn validate_heii_mode(&self,s:&DriverState)->Result<(),ForwardError>{
        if s.heii_above.is_some()!=self.config.heii_split{return Err(err("AXBI_HEII_MODE"))}
        if let Some(p)=&s.heii_above{self.transport.validate_state(p)?;}
        if s.hei_middle.is_some()!=self.config.hei_split{return Err(err("AXBI_HEI_MODE"))}
        if let Some(p)=&s.hei_middle{self.transport.validate_state(p)?;}
        if s.hi_below.is_some()!=self.config.reactive_hi{return Err(err("AXBI_REACTIVE_MODE"))}
        if let Some(p)=&s.hi_below{self.transport.validate_state(p)?;}
        Ok(())
    }
    fn move_heii_state(&self,s:&mut DriverState,g:&GeometrySnapshot)->Result<(),ForwardError>{
        self.validate_heii_mode(s)?;
        if let (Some(b),Some(m),Some(h))=(&s.hi_below,&s.hei_middle,&s.heii_above){
            let a=self.transport.move_four(&FourBands{below:b.clone(),low:self.photon_state(s),middle:m.clone(),high:h.clone()},g)?;
            Self::set_photon_state(s,a.low);s.hi_below=Some(a.below);s.hei_middle=Some(a.middle);s.heii_above=Some(a.high);
        }else if let (Some(m),Some(h))=(&s.hei_middle,&s.heii_above){
            let a=self.transport.move_bands(&ActiveBands{low:self.photon_state(s),middle:m.clone(),high:h.clone()},g)?;
            Self::set_photon_state(s,a.low);s.hei_middle=Some(a.middle);s.heii_above=Some(a.high);
        }else if let Some(p)=&s.heii_above{
            let a=self.transport.move_heii(&HeiiPools{below:self.photon_state(s),above:p.clone()},g)?;
            Self::set_photon_state(s,a.below);s.heii_above=Some(a.above);
        }Ok(())
    }
    pub fn endpoint_photo(&self,s:&DriverState)->Result<crate::igm_thermal::IgmPhotoInput,ForwardError>{
        self.validate_heii_mode(s)?;
        let g=self.background.point_at_scale(s.a)?.geometry()?;let nh=self.n_h0_cm3/s.a.powi(3);
        let mut photo=if let Some(p)=&s.heii_above{self.transport.heii_endpoint_photo(&HeiiPools{below:self.photon_state(s),above:p.clone()},&g,nh)?}else{self.transport.prepare(&self.photon_state(s),&g)?.evaluate([0.;3],nh,0.)?.photo};
        if let Some(p)=&s.hei_middle{let a=self.transport.prepare(p,&g)?.evaluate([0.;3],nh,0.)?.photo;for k in 0..3{photo.gamma_s[k]+=a.gamma_s[k];photo.heat_erg_per_absorber_s[k]+=a.heat_erg_per_absorber_s[k];}}
        Ok(photo)
    }
    fn validate_inactive(
        &self,
        state: &DriverState,
        geometry: &GeometrySnapshot,
    ) -> Result<(), ForwardError> {
        let count = self.transport.cell_count();
        if state.photon_inactive_number.len() != count
            || state.photon_inactive_energy_ref.len() != count
        {
            return Err(err("AXBI_INACTIVE_SHAPE"));
        }
        let rays = self.transport.ray_geometry(geometry)?;
        let edges = self.transport.edges();
        for j in 0..count {
            let n = f(state.photon_inactive_number[j])?;
            let u = f(state.photon_inactive_energy_ref[j])?;
            if n < 0.0 || u < 0.0 || (!self.config.inactive_hi_split && (n != 0.0 || u != 0.0)) {
                return Err(err("AXBI_INACTIVE_DOMAIN_OR_MODE"));
            }
            if n == 0.0 {
                if u != 0.0 {
                    return Err(err("AXBI_INACTIVE_EMPTY_ENERGY"));
                }
            } else {
                let i = j % self.energies.len();
                let scale = rays[j / self.energies.len()].scale;
                let upper = edges[i + 1].min(13.6 / scale);
                if u < edges[i] * n || u > upper * n {
                    return Err(err("AXBI_INACTIVE_SUPPORT_OR_REACTIVATION"));
                }
            }
        }
        Ok(())
    }
    /// [active N, active physical U, passive N, passive physical U].
    pub fn photon_pool_inventory(&self, state: &DriverState) -> Result<[f64; 4], ForwardError> {
        let geometry = self.background.point_at_scale(state.a)?.geometry()?;
        self.pool_inventory_with_geometry(state, &geometry)
    }
    fn pool_inventory_with_geometry(
        &self,
        state: &DriverState,
        geometry: &GeometrySnapshot,
    ) -> Result<[f64; 4], ForwardError> {
        self.validate_inactive(state, geometry)?;
        self.validate_heii_mode(state)?;
        let (mut n, mut u) = self.transport.inventory(&self.photon_state(state), geometry)?;
        if let Some(p)=&state.heii_above{let (a,b)=self.transport.inventory(p,geometry)?;n+=a;u+=b;}
        if let Some(p)=&state.hei_middle{let (a,b)=self.transport.inventory(p,geometry)?;n+=a;u+=b;}
        let rays = self.transport.ray_geometry(geometry)?;
        let mut pn = state.photon_inactive_number.iter().sum::<f64>();
        let mut pu = state
            .photon_inactive_energy_ref
            .iter()
            .enumerate()
            .map(|(j, &v)| v * rays[j / self.energies.len()].scale)
            .sum::<f64>();
        if let Some(p)=&state.hi_below{let (a,b)=self.transport.inventory(p,geometry)?;pn+=a;pu+=b;}
        Ok([n, u, f(pn)?, f(pu)?])
    }
    fn inventory_with_geometry(
        &self,
        state: &DriverState,
        geometry: &GeometrySnapshot,
    ) -> Result<(f64, f64), ForwardError> {
        let [n, u, pn, pu] = self.pool_inventory_with_geometry(state, geometry)?;
        Ok((f(n + pn)?, f(u + pu)?))
    }
    fn partition_inactive(
        &self,
        state: &mut DriverState,
        geometry: &GeometrySnapshot,
    ) -> Result<(), ForwardError> {
        if !self.config.inactive_hi_split {
            return Ok(());
        }
        self.validate_inactive(state, geometry)?;
        let partition = self
            .transport
            .partition_below_hi(&self.photon_state(state), geometry)?;
        let mut pn = state.photon_inactive_number.clone();
        let mut pu = state.photon_inactive_energy_ref.clone();
        self.transport.merge_inactive(
            &mut pn,
            &mut pu,
            &partition.inactive_number,
            &partition.inactive_energy_ref,
        )?;
        // Validate the complete candidate before committing either compartment.
        let mut next = state.clone();
        Self::set_photon_state(&mut next, partition.active);
        next.photon_inactive_number = pn;
        next.photon_inactive_energy_ref = pu;
        self.validate_inactive(&next, geometry)?;
        *state = next;
        Ok(())
    }
    /// Preserved infallible diagnostic API. Invalid photon state yields NaNs;
    /// every mutating production entry point validates the complete state.
    pub fn photon_inventory(&self, state: &DriverState) -> (f64, f64) {
        self.background
            .point_at_scale(state.a)
            .and_then(|p| p.geometry())
            .and_then(|g| self.inventory_with_geometry(state, &g))
            .unwrap_or((f64::NAN, f64::NAN))
    }
    /// Explicit delta fixture: q is reference-frame energy, with no redshift
    /// projection. This only seeds photon state; callers own source ledgers.
    pub fn seed_delta(
        &self,
        state: &mut DriverState,
        ray: usize,
        q: f64,
        count: f64,
    ) -> Result<(), ForwardError> {
        self.validate_heii_mode(state)?;
        if let (Some(b),Some(m),Some(h))=(&state.hi_below,&state.hei_middle,&state.heii_above){
            let g=self.background.point_at_scale(state.a)?.geometry()?;
            let mut delta=self.transport.empty_state();self.transport.add_delta(&mut delta,ray,q,count)?;
            let d=self.transport.partition_four(&delta,&g)?;
            let below=self.transport.merge_heii_states(b,&d.below)?;
            let low=self.transport.merge_heii_states(&self.photon_state(state),&d.low)?;
            let mid=self.transport.merge_heii_states(m,&d.middle)?;
            let high=self.transport.merge_heii_states(h,&d.high)?;
            Self::set_photon_state(state,low);state.hi_below=Some(below);state.hei_middle=Some(mid);state.heii_above=Some(high);
        }else if let (Some(m),Some(h))=(&state.hei_middle,&state.heii_above){
            let g=self.background.point_at_scale(state.a)?.geometry()?;
            let mut delta=self.transport.empty_state();self.transport.add_delta(&mut delta,ray,q,count)?;
            let d=self.transport.partition_bands(&delta,&g)?;
            let low=self.transport.merge_heii_states(&self.photon_state(state),&d.low)?;
            let mid=self.transport.merge_heii_states(m,&d.middle)?;
            let high=self.transport.merge_heii_states(h,&d.high)?;
            Self::set_photon_state(state,low);state.hei_middle=Some(mid);state.heii_above=Some(high);
        }else if let Some(p)=&state.heii_above{
            let g=self.background.point_at_scale(state.a)?.geometry()?;
            let mut delta=self.transport.empty_state();self.transport.add_delta(&mut delta,ray,q,count)?;
            let d=self.transport.partition_heii(&delta,&g)?;
            let low=self.transport.merge_heii_states(&self.photon_state(state),&d.below)?;
            let high=self.transport.merge_heii_states(p,&d.above)?;
            Self::set_photon_state(state,low);state.heii_above=Some(high);
        }else{
            let mut photons = self.photon_state(state);
            self.transport.add_delta(&mut photons, ray, q, count)?;
            Self::set_photon_state(state, photons);
        }
        Ok(())
    }
    fn binding(&self, gas: &IgmGasState) -> f64 {
        let chi = HHeModel::controlled_fixture().threshold_ev;
        let [x, y, z] = gas.fractions;
        chi[0] * x + self.n_he0_cm3 / self.n_h0_cm3 * (chi[1] * y + (chi[1] + chi[2]) * z)
    }
    pub fn total_energy(&self, s: &DriverState) -> Result<f64, ForwardError> {
        let (_, u) = self.photon_inventory(s);
        f(w_erg_per_h_to_ev(s.gas.w_erg_per_h)?
            + self.binding(&s.gas)
            + u
            + s.ledgers.escaped_u
            + s.ledgers.boundary_u
            + s.ledgers.thermal_work
            + s.ledgers.photon_work
            - s.ledgers.source_u
            - s.ledgers.cmb_input)
    }
    pub fn residuals(&self, s: &DriverState) -> Result<(f64, f64), ForwardError> {
        let (n, _) = self.photon_inventory(s);
        Ok((
            f(n + s.ledgers.absorbed_n + s.ledgers.boundary_n - s.ledgers.source_n)?,
            f(self.total_energy(s)? - self.initial_energy)?,
        ))
    }
    /// Legacy diagnostic nodal deposit only. Does not construct a physical
    /// DriverState: use seed_delta for complete N/U/support fixtures.
    /// Production injection/geometry/absorption never calls this method.
    pub fn deposit(
        &self,
        stocks: &mut [f64],
        ray: usize,
        energy: f64,
        count: f64,
    ) -> Result<(f64, f64), ForwardError> {
        if !energy.is_finite()
            || energy <= 0.0
            || !count.is_finite()
            || count < 0.0
            || ray >= self.source.angular_cells.len()
            || stocks.len() != self.energies.len() * self.source.angular_cells.len()
        {
            return Err(err("AXBI_DEPOSIT_DOMAIN"));
        }
        if energy < self.energies[0] {
            return Ok((count, count * energy));
        }
        if energy > *self.energies.last().unwrap() {
            return Err(err("AXBI_ABOVE_SUPPORT"));
        }
        let hi = self.energies.partition_point(|&e| e < energy);
        let offset = ray * self.energies.len();
        if hi == 0 || self.energies[hi] == energy {
            stocks[offset + hi] += count;
        } else {
            let lo = hi - 1;
            let w = (energy - self.energies[lo]) / (self.energies[hi] - self.energies[lo]);
            stocks[offset + lo] += count * (1.0 - w);
            stocks[offset + hi] += count * w;
        }
        Ok((0.0, 0.0))
    }
    pub fn geometry_map(&self, s: &mut DriverState, to: f64) -> Result<(), ForwardError> {
        if self.config.inactive_hi_split && to < s.a {
            return Err(err("AXBI_INACTIVE_REVERSE_GEOMETRY"));
        }
        let g0 = self.background.point_at_scale(s.a)?.geometry()?;
        let g1 = self.background.point_at_scale(to)?.geometry()?;
        let (_, old_u) = self.inventory_with_geometry(s, &g0)?;
        let (_, new_u) = self.inventory_with_geometry(s, &g1)?;
        let rays0=self.transport.ray_geometry(&g0)?;let rays1=self.transport.ray_geometry(&g1)?;
        let mut stable=0.;let mut cc=0.;
        for (j,r) in rays0.iter().enumerate(){
            for k in j*self.energies.len()..(j+1)*self.energies.len(){
              let e=s.photon_energy_ref[k]+s.photon_inactive_energy_ref[k]+s.heii_above.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hei_middle.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hi_below.as_ref().map_or(0.,|p|p.energy_ref[k]);
              let y=e*(r.scale-rays1[j].scale)-cc;let t=stable+y;cc=(t-stable)-y;stable=t;
            }
        }
        eprintln!("C4W_PRIM,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",s.a,to,old_u,new_u,old_u-new_u,stable);
        self.move_heii_state(s,&g1)?;
        self.partition_inactive(s, &g1)?;
        s.ledgers.photon_work += old_u - new_u;
        let old_w = w_erg_per_h_to_ev(s.gas.w_erg_per_h)?;
        s.gas = s.gas.adiabatic_to(s.a, to)?;
        let new_w=w_erg_per_h_to_ev(s.gas.w_erg_per_h)?;
        eprintln!("C4W_THERM,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",s.a,to,old_w,new_w,old_w-new_w,-old_w*(-2.*(to/s.a).ln()).exp_m1());
        s.ledgers.thermal_work += old_w - new_w;
        s.a = to;
        let eos = s
            .gas
            .eos(self.n_h0_cm3 / to.powi(3), self.n_he0_cm3 / to.powi(3))?;
        AxbiProvider.rates(eos.temperature_k)?;
        Ok(())
    }
    fn inject(&self, s: &mut DriverState, dt: f64) -> Result<(), ForwardError> {
        let geometry = self.background.point_at_scale(s.a)?.geometry()?;
        let mut photons = self.photon_state(s);
        let emitted = self
            .transport
            .inject(&mut photons, &geometry, 1.0 / s.a - 1.0, dt)?;
        s.ledgers.source_n += emitted.added_photons_per_h;
        s.ledgers.source_u += emitted.added_energy_ev_per_h;
        Self::set_photon_state(s, photons);
        Ok(())
    }
    fn evaluate(
        &self,
        context: &ResidualContext,
        unknown: [f64; 4],
        dt: f64,
        counter: &mut usize,
    ) -> Result<([f64; 4], StageStocks, IgmPointRhs), ForwardError> {
        if *counter >= self.config.max_rhs {
            return Err(err("AXBI_RHS_CAP"));
        }
        *counter += 1;
        context.evaluate(unknown, dt)
    }
    fn norm(&self, residual: [f64; 4], old_w: f64, new_w: f64) -> f64 {
        residual[0]
            .abs()
            .max(residual[1].abs())
            .max(residual[2].abs())
            .max(residual[3].abs() / old_w.abs().max(new_w.abs()).max(1e-6))
    }
    pub fn chemical_stage(
        &self,
        s: &mut DriverState,
        dt: f64,
        counter: &mut usize,
    ) -> Result<(), ForwardError> {
        self.chemical_stage_impl(s,dt,counter,None,None)
    }
    /// Explicit isolated stage budget; rejected candidates do not mutate state.
    pub fn chemical_stage_budgeted(&self,s:&mut DriverState,dt:f64,counter:&mut usize,budget:f64)->Result<(),ForwardError>{
        if !budget.is_finite() || budget<=0. {return Err(err("AXBI_COVARIANT_BUDGET_DOMAIN"));}
        self.chemical_stage_impl(s,dt,counter,None,Some(budget))
    }
    fn chemical_stage_impl(&self,s:&mut DriverState,dt:f64,counter:&mut usize,birth:Option<StageStocks>,budget:Option<f64>)->Result<(),ForwardError>{
        if self.config.ff_balance_mode>3 || self.config.ff_balance_mode!=0 && self.transport.general_history().is_none(){return Err(err("GENERAL_FF_BALANCE_MODE"))}
        if !dt.is_finite() || dt <= 0.0 {
            return Err(err("AXBI_STAGE_DT"));
        }
        let geometry = self.background.point_at_scale(s.a)?.geometry()?;
        let mut old = s.clone();
        self.move_heii_state(&mut old,&geometry)?;
        self.partition_inactive(&mut old, &geometry)?;
        // Quadrature reconstruction is fixed across the Newton residual/Jacobian
        // evaluations; only trial absorber densities enter backward Euler.
        let prepared = self
            .transport
            .prepare(&self.photon_state(&old), &geometry)?;
        let birth_number=birth.as_ref().map_or(0.,|p|p.primary.number.iter().sum::<f64>()+p.above.as_ref().map_or(0.,|a|a.number.iter().sum::<f64>())+p.middle.as_ref().map_or(0.,|a|a.number.iter().sum::<f64>()));
        let prepared_above=old.heii_above.as_ref().map(|p|self.transport.prepare(p,&geometry)).transpose()?.map(Arc::new);
        let birth_above=birth.as_ref().and_then(|p|p.above.as_ref()).map(|p|self.transport.prepare(p,&geometry)).transpose()?.map(Arc::new);
        let prepared_middle=old.hei_middle.as_ref().map(|p|self.transport.prepare(p,&geometry)).transpose()?.map(Arc::new);
        let birth_middle=birth.as_ref().and_then(|p|p.middle.as_ref()).map(|p|self.transport.prepare(p,&geometry)).transpose()?.map(Arc::new);
        // A continuous-birth input is not yet included in the old photon state.
        // Capture its moments before the immutable prepared absorption is made.
        let birth_u=if budget.is_some(){birth.as_ref().map(|p|p.primary.energy_ref.clone())}else{None};
        let birth_u_above=if budget.is_some(){birth.as_ref().and_then(|p|p.above.as_ref()).map(|p|p.energy_ref.clone())}else{None};
        let birth_u_middle=if budget.is_some(){birth.as_ref().and_then(|p|p.middle.as_ref()).map(|p|p.energy_ref.clone())}else{None};
        let rays=if budget.is_some(){Some(self.transport.ray_geometry(&geometry)?)}else{None};
        let ne=self.energies.len();
        let c=HHeModel::controlled_fixture();
        let nh=self.n_h0_cm3/old.a.powi(3);
        let fhe=self.n_he0_cm3/self.n_h0_cm3;
        let old_w=w_erg_per_h_to_ev(old.gas.w_erg_per_h)?;
        let defect=|x:[f64;4],stocks:&StageStocks,rhs:&IgmPointRhs|->Result<f64,ForwardError>{
            let rays=rays.as_ref().ok_or(err("AXBI_BUDGET_RAYS"))?;
            let d=std::array::from_fn::<_,3,_>(|i|x[i]-old.gas.fractions[i]);
            let db=c.threshold_ev[0]*d[0]+fhe*(c.threshold_ev[1]*d[1]+(c.threshold_ev[1]+c.threshold_ev[2])*d[2]);
            let mut sum=0_f64;let mut corr=0_f64;
            for (j,(&a,&b)) in old.photon_energy_ref.iter().zip(&stocks.primary.energy_ref).enumerate(){
                let du=(a-b+birth_u.as_ref().map_or(0.,|u|u[j]))*rays[j/ne].scale;
                let y=du-corr;let t=sum+y;corr=(t-sum)-y;sum=t;
                if let (Some(a),Some(b))=(&old.heii_above,&stocks.above){
                    let du=(a.energy_ref[j]-b.energy_ref[j]+birth_u_above.as_ref().map_or(0.,|u|u[j]))*rays[j/ne].scale;
                    let y=du-corr;let t=sum+y;corr=(t-sum)-y;sum=t;
                }
                if let (Some(a),Some(b))=(&old.hei_middle,&stocks.middle){
                    let du=(a.energy_ref[j]-b.energy_ref[j]+birth_u_middle.as_ref().map_or(0.,|u|u[j]))*rays[j/ne].scale;
                    let y=du-corr;let t=sum+y;corr=(t-sum)-y;sum=t;
                }
            }
            let dw=w_erg_per_h_to_ev(w_ev_per_h_to_erg(x[3])?)?-old_w;
            f(dw+db-sum+rhs.escape_erg_cm3_s*dt/(nh*c.ev_erg)-rhs.cmb_to_gas_erg_cm3_s*dt/(nh*c.ev_erg))
        };
        let merit=|x:[f64;4],r:[f64;4],stocks:&StageStocks,rhs:&IgmPointRhs|->Result<f64,ForwardError>{
            let norm=self.norm(r,old_w,x[3]);
            match budget{Some(b)=>f((norm/1e-11).max(defect(x,stocks,rhs)?.abs()/b)),None=>Ok(norm)}
        };
        let birth=birth.map(|p|self.transport.prepare(&p.primary,&geometry)).transpose()?.map(Arc::new);
        let context = ResidualContext {
            gas: old.gas,
            a: old.a,
            n_h0_cm3: self.n_h0_cm3,
            n_he0_cm3: self.n_he0_cm3,
            cells: self.transport.cell_count(),
            ff_balance_mode:self.config.ff_balance_mode,
            ff_spectrum:old.ff_spectrum.clone(),
            prepared: Arc::new(prepared),
            birth,
            prepared_above,birth_above,prepared_middle,birth_middle,
        };
        let mut x = [
            old.gas.fractions[0],
            old.gas.fractions[1],
            old.gas.fractions[2],
            old_w,
        ];
        for _ in 0..50 {
            let (residual, stocks, rhs) = self.evaluate(&context, x, dt, counter)?;
            let norm = self.norm(residual, old_w, x[3]);
            let score=merit(x,residual,&stocks,&rhs)?;
            if score <= if budget.is_some(){1.}else{1e-11} {
                let nh = self.n_h0_cm3 / old.a.powi(3);
                let c = HHeModel::controlled_fixture();
                let nold = old.photons.iter().sum::<f64>()+birth_number+old.heii_above.as_ref().map_or(0.,|p|p.number.iter().sum::<f64>())+old.hei_middle.as_ref().map_or(0.,|p|p.number.iter().sum::<f64>());
                let nnew = stocks.primary.number.iter().sum::<f64>()+stocks.above.as_ref().map_or(0.,|p|p.number.iter().sum::<f64>())+stocks.middle.as_ref().map_or(0.,|p|p.number.iter().sum::<f64>());
                let events = rhs.photo_events_cm3_s.map(|e| e * dt / nh);
                let event_total = events.iter().sum::<f64>();
                if (nold - nnew - event_total).abs() > 1e-10 * old.ledgers.source_n.max(1.0) {
                    return Err(err("AXBI_ABSORPTION_LEDGER"));
                }
                let mut next = old.clone();
                next.gas = IgmGasState::new([x[0], x[1], x[2]], w_ev_per_h_to_erg(x[3])?)?;
                Self::set_photon_state(&mut next, stocks.primary);next.heii_above=stocks.above;next.hei_middle=stocks.middle;next.ff_spectrum=stocks.ff;
                next.ledgers.absorbed_n += event_total;
                for k in 0..3 {
                    next.ledgers.photo_events[k] += events[k];
                    next.ledgers.rr_events[k] += rhs.rr_events_cm3_s[k] * dt / nh;
                    next.ledgers.ci_events[k] += rhs.ci_events_cm3_s[k] * dt / nh;
                    next.ledgers.ci_floor_events[k] += rhs.ci_floor_events_cm3_s[k] * dt / nh;
                }
                next.ledgers.dr_events += rhs.dr_events_cm3_s * dt / nh;
                next.ledgers.ce_cap_ev +=
                    rhs.ce_cap_cooling_erg_cm3_s.iter().sum::<f64>() * dt / (nh * c.ev_erg);
                next.ledgers.excluded_dr_ev +=
                    rhs.excluded_dr_cooling_erg_cm3_s * dt / (nh * c.ev_erg);
                next.ledgers.escaped_u += rhs.escape_erg_cm3_s * dt / (nh * c.ev_erg);
                if self.transport.general_history().is_some(){
                    let channels=rhs.cooling_channels()?;
                    let t=next.gas.eos(nh,self.n_he0_cm3/old.a.powi(3))?.temperature_k;
                    for (v,q) in next.cooling_ev.iter_mut().zip(channels){
                        *v+=q*dt/(nh*c.ev_erg);
                    }
                    next.ff_temp_ev_k+=channels[7]*dt/(nh*c.ev_erg)*t;
                }
                next.ledgers.cmb_input += rhs.cmb_to_gas_erg_cm3_s * dt / (nh * c.ev_erg);
                next.ff_abs_ev+=rhs.ff_absorption_erg_cm3_s*dt/(nh*c.ev_erg);
                next.max_newton_residual = next.max_newton_residual.max(norm);
// Research-only frozen-prepared chemistry increment map. No mutation of accepted state.
                {
                    static C4Y_COUNT:std::sync::atomic::AtomicUsize=std::sync::atomic::AtomicUsize::new(0);
                    let id=C4Y_COUNT.fetch_add(1,std::sync::atomic::Ordering::Relaxed);
                    if [1,23].contains(&id) {
                        let probe=||->Result<(),ForwardError>{
                            let source=|z:[f64;4]|->Result<([f64;4],[f64;3]),ForwardError>{
                                let (_,_,r)=context.evaluate(z,dt)?;
                                let gg=[dt*r.fraction_dt[0],dt*r.fraction_dt[1],dt*r.fraction_dt[2],dt*r.w_dt_erg_per_h_s/c.ev_erg];
                                let a=dt/(nh*c.ev_erg);
                                Ok((gg,[a*r.escape_erg_cm3_s,a*r.cmb_to_gas_erg_cm3_s,a*r.photo_input_erg_cm3_s]))
                            };
                            let (g0,o0)=source(x)?;
                            let oldx=[context.gas.fractions[0],context.gas.fractions[1],context.gas.fractions[2],old_w];
                            let sc=[oldx[0].abs().max(1e-8),oldx[1].abs().max(1e-8),x[2].abs().max(1e-10),old_w.abs().max(1e-6)];
// Frozen-prepared analytic chemistry Jacobian; explicit cold-branch guard.
let nhe=context.n_he0_cm3/context.a.powi(3);
let gas=IgmGasState::new([x[0],x[1],x[2]],w_ev_per_h_to_erg(x[3])?)?;
let eos=gas.eos(nh,nhe)?;let t=eos.temperature_k;let ne=eos.electron_density_cm3;
let rr=crate::igm_rates::igm_rates(t)?;
if !(t<5500. && rr.dr_cm3_s==0. && rr.ci_cm3_s.iter().all(|&v|v==1e-20)){return Err(err("C4Z cold branch"));}
let a=[nh*(1.-x[0]),nhe*(1.-x[1]-x[2]),nhe*x[1]];
let ion=[nh*x[0],nhe*x[1],nhe*x[2]];
let mut pools:Vec<(&PreparedAbsorption,u8)>=vec![(&context.prepared,if context.birth.is_some(){1}else{0})];
if let Some(b)=&context.birth{pools.push((b,2));}
if let Some(b)=&context.prepared_above{pools.push((b,if context.birth_above.is_some(){1}else{0}));}
if let Some(b)=&context.birth_above{pools.push((b,2));}
if let Some(b)=&context.prepared_middle{pools.push((b,if context.birth_middle.is_some(){1}else{0}));}
if let Some(b)=&context.birth_middle{pools.push((b,2));}
let mut g=[0.;3];let mut dg=[[0.;3];3];
for &(p,k) in &pools{let v=p.c4i_summary(a,nh,dt,k)?;let j=p.c4i_tangent(a,nh,dt,k);for i in 0..3{g[i]+=v[i+2];for l in 0..3{dg[i][l]+=j[i+2][l];}}}
let da=[[-nh,0.,0.,0.],[0.,-nhe,-nhe,0.],[0.,nhe,0.,0.]];
let di=[[nh,0.,0.,0.],[0.,nhe,0.,0.],[0.,0.,nhe,0.]];
let dn=[nh,nhe,2.*nhe,0.];let f=(t/1e6).powf(0.7);let slopes=[-0.6353,-0.6353,-0.7-0.7*f/(1.+f)];
let mut jac=[[0.;4];3];let mut net=[0.;3];
for i in 0..3{
 net[i]=a[i]*(g[i]+ne*rr.ci_cm3_s[i])-ne*ion[i]*rr.rr_cm3_s[i];
 for j in 0..4{
  let dtlog=(if j==3{1./x[3]}else{0.})-dn[j]/(nh+nhe+ne);
  let dp=g[i]*da[i][j]+a[i]*(0..3).map(|l|dg[i][l]*da[l][j]).sum::<f64>();
  let dci=rr.ci_cm3_s[i]*(dn[j]*a[i]+ne*da[i][j]);
  let drr=rr.rr_cm3_s[i]*(dn[j]*ion[i]+ne*di[i][j]+ne*ion[i]*slopes[i]*dtlog);
  jac[i][j]=dp+dci-drr;
 }
}
let analytic=[dt*net[0]/nh,dt*(net[1]-net[2])/nhe,dt*net[2]/nhe];
let aj:[ [f64;4];3]=std::array::from_fn(|i|std::array::from_fn(|j|dt*(if i==0{jac[0][j]/nh}else if i==1{(jac[1][j]-jac[2][j])/nhe}else{jac[2][j]/nhe})));
let mut line=format!("C4Z_RATE,{id},{nh:.17e},{nhe:.17e},{t:.17e},{ne:.17e},{dt:.17e}");
for v in x.into_iter().chain(sc).chain(g).chain(dg.into_iter().flatten()).chain(analytic).chain(g0).chain(aj.into_iter().flatten()).chain(rr.ci_cm3_s).chain(rr.rr_cm3_s){line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
                            let mut mats=[[[0.;4];4];2];
                            for (k,amp) in [1e-3,1e-4].into_iter().enumerate(){
                                for j in 0..4{
                                    let h=amp*sc[j];let mut zp=x;let mut zm=x;zp[j]+=h;zm[j]-=h;
                                    let (gp,_)=source(zp)?;let gm=source(zm);
                                    for i in 0..4 {
                                        let df=if let Ok((ref g,_))=gm{(gp[i]-g[i])/(zp[j]-zm[j])}else{(gp[i]-g0[i])/(zp[j]-x[j])};
                                        mats[k][i][j]= (if i==j{1.}else{0.})-df*sc[j]/sc[i];
                                    }
                                }
                            }
                            let A=mats[1];
                            let gain=(0..4).map(|i|(0..4).map(|j|((if i==j{1.}else{0.})-A[i][j]).abs()).sum::<f64>()).fold(0.,f64::max);
                            let mut line=format!("C4Y_BASE,{id},{:.17e},{:.17e},{:.17e}",old.a,dt,gain);
                            for v in x.into_iter().chain(oldx).chain(sc).chain(g0).chain(o0).chain(residual).chain(mats.into_iter().flatten().flatten()){line.push_str(&format!(",{v:.17e}"));}
                            eprintln!("{line}");
                            for j in [0,1,3]{
                              for amp in [1e-3,1e-8,1e-13]{
                                let mut b=[0.;4];b[j]=amp;let lin=solve4(A,b)?;
                                let mut d=lin;let mut rr=[0.;4];let mut actual=[0.;4];let mut obs=[0.;3];let mut dgg=[0.;4];let mut nit=0;let mut ok=true;
                                for k in 0..8{
                                  nit=k+1;
                                  let zz=std::array::from_fn(|i|x[i]+sc[i]*d[i]);
                                  match source(zz){
                                    Ok((g,o))=>{
                                      dgg=std::array::from_fn(|i|g[i]-g0[i]);obs=std::array::from_fn(|i|o[i]-o0[i]);actual=std::array::from_fn(|i|(zz[i]-x[i])/sc[i]);
                                      rr=std::array::from_fn(|i|d[i]-b[i]-dgg[i]/sc[i]);
                                      if rr.iter().map(|x|x.abs()).fold(0.,f64::max)<=amp*2e-12{break;}
                                      let step=solve4(A,rr.map(|r|-r))?;
                                      d=std::array::from_fn(|i|d[i]+step[i]);
                                    },Err(_)=>{ok=false;break;}
                                  }
                                }
                                // Re-evaluate at the final d, even if the cap was reached.
                                if ok {
                                  let zz=std::array::from_fn(|i|x[i]+sc[i]*d[i]);
                                  match source(zz){
                                    Ok((g,o))=>{dgg=std::array::from_fn(|i|g[i]-g0[i]);obs=std::array::from_fn(|i|o[i]-o0[i]);actual=std::array::from_fn(|i|(zz[i]-x[i])/sc[i]);rr=std::array::from_fn(|i|d[i]-b[i]-dgg[i]/sc[i]);},
                                    Err(_)=>{ok=false;}
                                  }
                                }
                                if !ok{eprintln!("C4Y_REFUSED,{id},{j},{amp:.17e}");continue;}
                                let mut line=format!("C4Y_ROOT,{id},{j},{amp:.17e},{nit}");
                                for v in lin.into_iter().chain(d).chain(actual).chain(rr).chain(dgg).chain(obs){line.push_str(&format!(",{v:.17e}"));}
                                eprintln!("{line}");
                              }
                            }
                            Ok(())
                        };
                        if let Err(e)=probe(){eprintln!("C4Y_ERROR,{id},{e:?}");}
                    }
                }
                let mut c4i_local_jac:Option<[[f64;4];4]>=None;
                // C4H research-only accepted chemical-substage diagnostic. No counter or state changes.
                if std::env::var_os("R118C4H_STAGE").is_some() {
                    static C4H_COUNT: std::sync::atomic::AtomicUsize=std::sync::atomic::AtomicUsize::new(0);
                    let ci=C4H_COUNT.fetch_add(1,std::sync::atomic::Ordering::Relaxed);
                    if ci<3 {
                        let c4eval=|z:[f64;4]|->Result<([f64;6],[f64;4]),ForwardError>{
                            let (r,_,v)=context.evaluate(z,dt)?;
                            let w=dt*v.w_dt_erg_per_h_s/c.ev_erg;
                            Ok(([dt*v.fraction_dt[0],dt*v.fraction_dt[1],dt*v.fraction_dt[2],w,dt*v.cmb_to_gas_erg_cm3_s/(nh*c.ev_erg),dt*v.escape_erg_cm3_s/(nh*c.ev_erg)],r))
                        };
                        if let Ok((v0,r0))=c4eval(x) {
                            eprintln!("C4H_STAGE,base,{ci},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",old.a,dt,x[0],x[1],x[2],x[3]);
                            let mut jac=[[0.;4];4];let mut ok=true;
                            for j in 0..4 {for k in 0..2 {
                                let h=(if j==3{1e-8}else{1e-7})*(1+k) as f64;
                                let eval=|a:f64|{let mut z=x;z[j]+=a*h;c4eval(z)};
                                let p=eval(1.);let m=eval(-1.);
                                let q=match (p,m){
                                    (Ok((p,rp)),Ok((m,rm)))=>Some((0,std::array::from_fn::<_,6,_>(|i|(p[i]-m[i])/(2.*h)),std::array::from_fn::<_,4,_>(|i|(rp[i]-rm[i])/(2.*h)))),
                                    (Ok((p,rp)),Err(_))=>eval(2.).ok().map(|(p2,r2)|(1,std::array::from_fn(|i|(4.*(p[i]-v0[i])-(p2[i]-v0[i]))/(2.*h)),std::array::from_fn(|i|(4.*(rp[i]-r0[i])-(r2[i]-r0[i]))/(2.*h)))),
                                    (Err(_),Ok((m,rm)))=>eval(-2.).ok().map(|(m2,r2)|(-1,std::array::from_fn(|i|(-4.*(m[i]-v0[i])+(m2[i]-v0[i]))/(2.*h)),std::array::from_fn(|i|(-4.*(rm[i]-r0[i])+(r2[i]-r0[i]))/(2.*h)))),
                                    _=>None};
                                if let Some((sg,d,rr))=q{let mut line=format!("C4H_STAGE,col,{ci},{j},{k},{sg}");for v in d.into_iter().chain(rr){line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");if k==1{for i in 0..4{jac[i][j]=(if i==j{1.}else{0.})-d[i];}}}
                                else{ok=false;eprintln!("C4H_STAGE,invalid,{ci},{j},{k}");}
                            }}
                            if ok { c4i_local_jac=Some(jac); if let Ok(v)=solve4(jac,[1.,0.,0.,0.]) {
                                let eps=1e-7;let z=std::array::from_fn(|i|x[i]+eps*v[i]);
                                if let Ok((_,rr))=c4eval(z){let err=(0..4).map(|i|(rr[i]-r0[i]-if i==0{eps}else{0.}).abs()/eps).fold(0_f64,f64::max);eprintln!("C4H_STAGE,check,{ci},{err:.17e}");}
                            }}
                        }
                    }
                }

                // C4I: diagnostic only, fixed prepared context and local gas response.
                if std::env::var_os("R118C4I_TRANSPORT").is_some(){
                    static C4I_COUNT:std::sync::atomic::AtomicUsize=std::sync::atomic::AtomicUsize::new(0);
                    let ci=C4I_COUNT.fetch_add(1,std::sync::atomic::Ordering::Relaxed);
                    if ci<3{
                        let a=[nh*(1.-x[0]),self.n_he0_cm3/old.a.powi(3)*(1.-x[1]-x[2]),self.n_he0_cm3/old.a.powi(3)*x[1]];
                        let mut pools:Vec<(&PreparedAbsorption,u8,usize)>=Vec::new();
                        pools.push((&context.prepared,if context.birth.is_some(){1}else{0},0));
                        if let Some(b)=&context.birth{pools.push((b,2,1));}
                        if let Some(b)=&context.prepared_above{pools.push((b,if context.birth_above.is_some(){1}else{0},0));}
                        if let Some(b)=&context.birth_above{pools.push((b,2,1));}
                        if let Some(b)=&context.prepared_middle{pools.push((b,if context.birth_middle.is_some(){1}else{0},0));}
                        if let Some(b)=&context.birth_middle{pools.push((b,2,1));}
                        let combine=|a:[f64;3]|->Result<[f64;13],ForwardError>{
                            let mut v=[0.;13];for &(p,scheme,_) in &pools{let q=p.c4i_summary(a,nh,dt,scheme)?;for i in 0..13{v[i]+=q[i];}}Ok(v)
                        };
                        if let Ok(base)=combine(a){
                            let mut j=[[0.;3];13];let mut oldstock=[0.;13];let mut birthstock=[0.;13];
                            for &(p,scheme,k) in &pools{
                                let d=p.c4i_tangent(a,nh,dt,scheme);let q=p.c4i_summary(a,nh,dt,scheme)?;
                                for i in 0..13{for l in 0..3{j[i][l]+=d[i][l];}if k==0{oldstock[i]+=q[i];}else{birthstock[i]+=q[i];}}
                            }
                            let mut line=format!("C4I_TRANS,base,{ci},{:.17e},{:.17e},{:.17e},{:.17e}",nh,a[0],a[1],a[2]);for v in base.into_iter().chain(oldstock).chain(birthstock){line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
                            for l in 0..3{
                                let h=nh*1e-4;let mut b=a;b[l]+=h;let p=combine(b)?;
                                let (fd,mode)=if a[l]>=h{b[l]=a[l]-h;let m=combine(b)?;(std::array::from_fn::<_,13,_>(|i|(p[i]-m[i])/(2.*h)),0)}
                                else{b[l]=a[l]+2.*h;let q=combine(b)?;(std::array::from_fn::<_,13,_>(|i|(4.*(p[i]-base[i])-(q[i]-base[i]))/(2.*h)),1)};
                                let mut line=format!("C4I_TRANS,col,{ci},{l},{mode}");for i in 0..13{line.push_str(&format!(",{:.17e}",j[i][l]));}for v in fd{line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
                            }
                            // Scaling a prepared pool keeps reconstruction/geometry fixed, and exposes incoming amplitude derivative.
                            let amp=|k:usize,f:f64,z:[f64;4]|->Result<([f64;4],[f64;6]),ForwardError>{
                                let mut cc=context.clone();let scaled=|p:&Arc<PreparedAbsorption>|Arc::new(p.c4i_scaled(f));
                                if k==0{cc.prepared=scaled(&cc.prepared);cc.prepared_above=cc.prepared_above.as_ref().map(scaled);cc.prepared_middle=cc.prepared_middle.as_ref().map(scaled);}
                                else{cc.birth=cc.birth.as_ref().map(scaled);cc.birth_above=cc.birth_above.as_ref().map(scaled);cc.birth_middle=cc.birth_middle.as_ref().map(scaled);}
                                let (r,_,v)=cc.evaluate(z,dt)?;Ok((r,[dt*v.fraction_dt[0],dt*v.fraction_dt[1],dt*v.fraction_dt[2],dt*v.w_dt_erg_per_h_s/c.ev_erg,dt*v.cmb_to_gas_erg_cm3_s/(nh*c.ev_erg),dt*v.escape_erg_cm3_s/(nh*c.ev_erg)]))
                            };
                            for k in 0..2{for m in 0..2{let h=if m==0{1e-3}else{2e-3};let (_,p)=amp(k,1.+h,x)?;let (_,n)=amp(k,1.-h,x)?;let mut line=format!("C4I_TRANS,amp,{ci},{k},{m}");let d=std::array::from_fn::<_,6,_>(|i|(p[i]-n[i])/(2.*h));for v in d{line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
                                if m==0{if let Some(j)=c4i_local_jac{if let Ok(v)=solve4(j,[d[0],d[1],d[2],d[3]]){let eps=0.01;let z=std::array::from_fn(|i|x[i]+eps*v[i]);if let (Ok((r0,_)),Ok((r1,_)))=(amp(k,1.,x),amp(k,1.+eps,z)){let err=(0..4).map(|i|(r1[i]-r0[i]).abs()/eps).fold(0_f64,f64::max);eprintln!("C4I_TRANS,check,{ci},{k},{err:.17e}");}}}} }}
                        }
                    }
                }

                // C4J: selected actual cells; no state mutation.
                if std::env::var_os("R118C4J_SHAPE").is_some(){
                    static C4J_COUNT:std::sync::atomic::AtomicUsize=std::sync::atomic::AtomicUsize::new(0);
                    let ci=C4J_COUNT.fetch_add(1,std::sync::atomic::Ordering::Relaxed);
                    if ci<3{
                        let a=[nh*(1.-x[0]),self.n_he0_cm3/old.a.powi(3)*(1.-x[1]-x[2]),self.n_he0_cm3/old.a.powi(3)*x[1]];
                        let ray=self.transport.ray_geometry(&geometry)?;let scales:Vec<_>=ray.iter().map(|v|v.scale).collect();
                        let mut pools:Vec<(usize,&PreparedAbsorption,u8)>=vec![(0,&context.prepared,if context.birth.is_some(){1}else{0})];
                        if let Some(b)=&context.birth{pools.push((1,b,2));}
                        for (pool,p,scheme) in pools{
                            for(k,n,lo,hi,mean,beta,category)in p.c4j_cells(&scales,ne){
                                let rr=scales[k/ne];let ms=(mean-lo).min(hi-mean);
                                let base=p.c4j_local_cell(k,rr,0.,0.)?;
                                let(shape,geom,dn,du)=base.c4j_fixed_score(rr,ms,a,nh,dt,scheme)?;
                                let v=base.c4i_summary(a,nh,dt,scheme)?;
                                let mut line=format!("C4J_SHAPE,base,{ci},{pool},{category},{k},{n:.17e},{lo:.17e},{hi:.17e},{mean:.17e},{beta:.17e},{rr:.17e},{dn:.17e},{du:.17e},{}",base.node_count());
                                for w in v.into_iter().chain(shape).chain(geom){line.push_str(&format!(",{w:.17e}"));}eprintln!("{line}");
                                for j in 0..2{
                                    let h=if j==0{1e-3}else{1e-4};
                                    for mode in 0..2{
                                        let (sm,sg)=if mode==0{(h*ms,0.)}else{(0.,h)};
                                        let plus=p.c4j_local_cell(k,rr,sm,sg)?;let minus=p.c4j_local_cell(k,rr,-sm,-sg)?;
                                        let vp=plus.c4i_summary(a,nh,dt,scheme)?;let vm=minus.c4i_summary(a,nh,dt,scheme)?;
                                        let mut line=format!("C4J_SHAPE,col,{ci},{pool},{category},{k},{mode},{j},{},{}",plus.node_count(),minus.node_count());for i in 0..13{line.push_str(&format!(",{:.17e}",(vp[i]-vm[i])/(2.*h)));}eprintln!("{line}");
                                        if j==0 && category==0{
                                            let residual=|q:&PreparedAbsorption,z:[f64;4]|->Result<([f64;4],[f64;6]),ForwardError>{
                                                let mut cc=context.clone();let q=Arc::new(p.c4j_replace_cell(k,q));if pool==0{cc.prepared=q;}else{cc.birth=Some(q);}
                                                let (r,_,v)=cc.evaluate(z,dt)?;Ok((r,[dt*v.fraction_dt[0],dt*v.fraction_dt[1],dt*v.fraction_dt[2],dt*v.w_dt_erg_per_h_s/c.ev_erg,dt*v.cmb_to_gas_erg_cm3_s/(nh*c.ev_erg),dt*v.escape_erg_cm3_s/(nh*c.ev_erg)]))
                                            };
                                            let (_,rp)=residual(&plus,x)?;let (_,rm)=residual(&minus,x)?;let z=std::array::from_fn::<_,6,_>(|i|(rp[i]-rm[i])/(2.*h));
                                            let mut line=format!("C4J_SHAPE,gas,{ci},{pool},{category},{k},{mode}");
                                            for v in z{line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                // C4K: one actual prepared cell, controlled local geometry/mean probes.
                if std::env::var_os("R118C4K_MOVING").is_some(){
                    static C4K_COUNT:std::sync::atomic::AtomicUsize=std::sync::atomic::AtomicUsize::new(0);
                    let ci=C4K_COUNT.fetch_add(1,std::sync::atomic::Ordering::Relaxed);
                    if ci==0{
                        let a=[nh*(1.-x[0]),self.n_he0_cm3/old.a.powi(3)*(1.-x[1]-x[2]),self.n_he0_cm3/old.a.powi(3)*x[1]];
                        let ray=self.transport.ray_geometry(&geometry)?;let scales:Vec<_>=ray.iter().map(|v|v.scale).collect();
                        if let Some(p)=&context.birth{
                            let cell=p.c4j_cells(&scales,ne).into_iter().find(|x|x.6==0).ok_or(err("C4K_CELL"))?;
                            let(k,n,lo,hi,mean,beta,_)=cell;let width=hi-lo;
                            eprintln!("C4K_SOURCE,{k},{n:.17e},{lo:.17e},{hi:.17e},{mean:.17e},{beta:.17e},{:.17e}",scales[k/ne]);
                            let targets=[(mean,scales[k/ne]),(mean,13.60/mean),(hi-width/100.,13.60/(hi-width/100.)),(mean,13.60/lo),(hi-width/60.,13.60/mean)];
                            for (id,(m0,r0)) in targets.into_iter().enumerate(){
                                let ms=(m0-lo).min(hi-m0);let b=p.c4j_local_cell(k,r0,m0-mean,0.)?;b.c4k_dump(id,0,0.,r0,m0,a,nh,dt,2)?;
                                for mode in [0,1]{
                                    for h in [0.001,0.0001,-0.001,-0.0001]{
                                        let m=m0+if mode==0{h*ms}else{0.};let r=r0*f64::exp(if mode==1{h}else{0.});
                                        match p.c4j_local_cell(k,r,m-mean,0.){
                                            Ok(q)=>q.c4k_dump(id,mode,h,r,m,a,nh,dt,2)?,
                                            Err(e)=>eprintln!("C4K_INVALID,{id},{mode},{h:.17e},{e:?}"),
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                // C4L research-only controlled local implicit stage with moving reconstruction.
                if std::env::var_os("R118C4L_IMPLICIT").is_some(){
                    static C4L_COUNT:std::sync::atomic::AtomicUsize=std::sync::atomic::AtomicUsize::new(0);
                    if C4L_COUNT.fetch_add(1,std::sync::atomic::Ordering::Relaxed)==0{
                        let probe=||->Result<(),ForwardError>{
                            let ray=self.transport.ray_geometry(&geometry)?;let scales:Vec<_>=ray.iter().map(|v|v.scale).collect();
                            let p=context.birth.as_ref().ok_or(err("C4L_NO_BIRTH"))?;
                            let cell=p.c4j_cells(&scales,ne).into_iter().find(|v|v.6==0).ok_or(err("C4L_NO_CELL"))?;
                            let (k,n,lo,hi,mean,beta,_)=cell;
                            eprintln!("C4L_SOURCE,{k},{n:.17e},{lo:.17e},{hi:.17e},{mean:.17e},{beta:.17e},{:.17e}",scales[k/ne]);
                            let norm=|v:[f64;4]|->f64{let scale=[x[0].abs().max(1e-5),1e-8,1e-12,x[3].abs().max(1e-5)];(0..4).map(|i|v[i].abs()/scale[i]).fold(0.,f64::max)};
                            let jac=|cc:&ResidualContext,z:[f64;4],r:[f64;4]|->Result<[[f64;4];4],ForwardError>{
                                let mut a=[[0.;4];4];
                                for j in 0..4 {
                                    let h=(1e-5*z[j].abs()).max(if j==3{1e-9}else{1e-10});let mut p=z;let mut m=z;p[j]+=h;m[j]-=h;
                                    let rp=cc.evaluate(p,dt)?.0;let rm=cc.evaluate(m,dt);
                                    for i in 0..4 {a[i][j]=if let Ok((rr,_,_))=&rm{(rp[i]-rr[i])/(2.*h)}else{(rp[i]-r[i])/h};}
                                }Ok(a)
                            };
                            let root=|cc:&ResidualContext,mut z:[f64;4]|->Result<([f64;4],f64,usize),ForwardError>{
                                for it in 0..16{
                                    let r=cc.evaluate(z,dt)?.0;let v=norm(r);
                                    if v<5e-15{return Ok((z,v,it))}
                                    let direction=solve4(jac(cc,z,r)?,r.map(|v|-v))?;
                                    let mut alpha=1.;let mut moved=false;
                                    for _ in 0..30{
                                        let zz=std::array::from_fn(|i|z[i]+alpha*direction[i]);
                                        if let Ok((r1,_,_))=cc.evaluate(zz,dt){
                                            if norm(r1)<v{z=zz;moved=true;break;}
                                        }alpha*=0.5;
                                    }
                                    if !moved{if v<1e-12{return Ok((z,v,it))}return Err(err("C4L_LOCAL_LINESEARCH"))}
                                }Err(err("C4L_LOCAL_ITERATIONS"))
                            };
                            let observables=|cc:&ResidualContext,local:&PreparedAbsorption,z:[f64;4]|->Result<([f64;4],[f64;21]),ForwardError>{
                                let (r,s,v)=cc.evaluate(z,dt)?;let a=[nh*(1.-z[0]),self.n_he0_cm3/old.a.powi(3)*(1.-z[1]-z[2]),self.n_he0_cm3/old.a.powi(3)*z[1]];
                                let q=local.c4i_summary(a,nh,dt,2)?;
                                let mut out=[0.;21];
                                out[0]=s.primary.number.iter().sum::<f64>()+s.above.as_ref().map_or(0.,|x|x.number.iter().sum::<f64>())+s.middle.as_ref().map_or(0.,|x|x.number.iter().sum::<f64>());
                                out[1]=s.primary.energy_ref.iter().sum::<f64>()+s.above.as_ref().map_or(0.,|x|x.energy_ref.iter().sum::<f64>())+s.middle.as_ref().map_or(0.,|x|x.energy_ref.iter().sum::<f64>());
                                for i in 0..3{out[2+i]=dt*v.photo_events_cm3_s[i]/nh;}
                                out[5]=dt*v.w_dt_erg_per_h_s/c.ev_erg;out[6]=dt*v.cmb_to_gas_erg_cm3_s/(nh*c.ev_erg);out[7]=dt*v.escape_erg_cm3_s/(nh*c.ev_erg);
                                out[8..].copy_from_slice(&q);Ok((r,out))
                            };
                            for (scenario,r0) in [13.60/mean,13.60/lo].into_iter().enumerate(){
                                for (ampid,amp) in [1.,1e4].into_iter().enumerate(){
                                    let make=|ep:f64|->Result<(ResidualContext,PreparedAbsorption),ForwardError>{
                                        let q=p.c4j_local_cell(k,r0,0.,ep)?.c4i_scaled(amp);
                                        let mut cc=context.clone();cc.birth=Some(Arc::new(p.c4l_replace_cell(k,&q)));Ok((cc,q))
                                    };
                                    let (cc,b)=make(0.)?;let (z,rnorm,it)=root(&cc,x)?;
                                    let (r0,o0)=observables(&cc,&b,z)?;let a=jac(&cc,z,r0)?;
                                    // Independent gas-output Jacobian. Use the same admissible one-sided fallback at abundance boundary.
                                    let mut jx=[[0.;4];21];
                                    for j in 0..4{
                                        let h=(1e-5*z[j].abs()).max(if j==3{1e-9}else{1e-10});let mut zp=z;let mut zm=z;zp[j]+=h;zm[j]-=h;
                                        let op=observables(&cc,&b,zp)?.1;let om=observables(&cc,&b,zm);
                                        for i in 0..21{jx[i][j]=if let Ok((_,ref q))=om{(op[i]-q[i])/(2.*h)}else{(op[i]-o0[i])/h};}
                                    }
                                    let mut line=format!("C4L_BASE,{scenario},{ampid},{amp:.17e},{rnorm:.17e},{it},{}",b.node_count());for v in z.into_iter().chain(r0).chain(o0).chain(a.into_iter().flatten()).chain(jx.into_iter().flatten()){line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
                                    for sign in [1.,-1.]{
                                        for h in [0.001,0.0001]{
                                            let (cc1,b1)=make(sign*h)?;
                                            let (rp,op)=observables(&cc1,&b1,z)?;
                                            let rp=std::array::from_fn::<_,4,_>(|i|(rp[i]-r0[i])/h);
                                            let d=solve4(a,rp.map(|v|-v))?;
                                            let (z1,res,it1)=root(&cc1,z)?;
                                            let (_,o1)=observables(&cc1,&b1,z1)?;
                                            let pred=std::array::from_fn::<_,21,_>(|i|(op[i]-o0[i])/h+(0..4).map(|j|jx[i][j]*d[j]).sum::<f64>());
                                            let fd=std::array::from_fn::<_,4,_>(|i|(z1[i]-z[i])/h);
                                            let fo=std::array::from_fn::<_,21,_>(|i|(o1[i]-o0[i])/h);
                                            let mut line=format!("C4L_DIR,{scenario},{ampid},{sign:.0},{h:.17e},{res:.17e},{it1},{}",b1.node_count());
                                            for v in d.into_iter().chain(fd).chain(pred).chain(fo).chain(rp){line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
                                        }
                                    }
                                }
                            }Ok(())
                        };
                        if let Err(e)=probe(){eprintln!("C4L_ERROR,{e:?}");}
                    }
                }

                *s = next;
                return Ok(());
            }
            let columns_context = context.clone();
            let jac = jacobian_columns(
                &self.transport.shared_pool(),
                self.config.parallel_jacobian_columns,
                x,
                residual,
                counter,
                self.config.max_rhs,
                move |unknown| columns_context.evaluate(unknown, dt).map(|v| v.0),
            )?;
            let direction = solve4(jac, residual.map(|r| -r))?;
            let mut alpha = 1.0;
            let mut accepted = None;
            for _ in 0..40 {
                let trial = std::array::from_fn(|i| x[i] + alpha * direction[i]);
                if let Ok((r, stocks, rhs)) = self.evaluate(&context, trial, dt, counter) {
                    if merit(trial,r,&stocks,&rhs).is_ok_and(|m|m<score) {
                        accepted = Some(trial);
                        break;
                    }
                }
                alpha *= 0.5;
            }
            x = accepted.ok_or(err("AXBI_NEWTON_LINESEARCH"))?;
        }
        Err(err("AXBI_NEWTON_ITERATIONS"))
    }
    /// Bound for one tentative submap. Only the two fine halves are retained.
    /// The count reserve cannot grow when an execution cap is extended.
    pub fn tentative_energy_budget(&self,from:f64,to:f64)->Result<Option<f64>,ForwardError>{
        if self.config.energy_budget_ev_per_h==0.{return Ok(None)}
        if !from.is_finite()||!to.is_finite()||from<=0.||to<=from{return Err(err("AXBI_COVARIANT_BUDGET_DOMAIN"))}
        let span=(21./(1.+self.config.end_zbar)).ln();
        let frac=self.config.energy_budget_count_fraction;
        let width=(1.-frac)*((to-from)/from).ln_1p()/span;
        let count=if frac>0.{frac/(2.*self.config.energy_budget_count_cap as f64)}else{0.};
        let b=self.config.energy_budget_ev_per_h*(width+count);
        if !b.is_finite()||b<=0.{return Err(err("AXBI_COVARIANT_BUDGET_DOMAIN"))}
        Ok(Some(b))
    }
    fn tentative(
        &self,
        old: &DriverState,
        to: f64,
        counter: &mut usize,
    ) -> Result<DriverState, ForwardError> {
        let mut s = old.clone();
        let mid = (old.a * to).sqrt();
        let dt = if let Some(h)=self.transport.general_history(){h.dt(old.a,to)?}else{self.background.interval_increment(old.a, to)?.proper_time_s};
        let budget=self.tentative_energy_budget(old.a,to)?;
        let chemical_budget=budget.map(|b|b*self.config.energy_budget_chemical_fraction);
        self.geometry_map(&mut s, mid)?;
        if self.config.continuous_birth{
            let geometry=self.background.point_at_scale(s.a)?.geometry()?;
            let (birth,emitted)=if self.config.hei_split{
                let (p,l)=self.transport.inject_bands(&geometry,1./s.a-1.,dt)?;
                (StageStocks{primary:p.low,above:Some(p.high),middle:Some(p.middle),ff:None},l)
            }else if self.config.heii_split{
                let (p,l)=self.transport.inject_heii(&geometry,1./s.a-1.,dt)?;
                (StageStocks{primary:p.below,above:Some(p.above),middle:None,ff:None},l)
            }else{
                let mut p=self.transport.empty_state();let l=self.transport.inject(&mut p,&geometry,1./s.a-1.,dt)?;
                (StageStocks{primary:p,above:None,middle:None,ff:None},l)
            };
            s.ledgers.source_n+=emitted.added_photons_per_h;s.ledgers.source_u+=emitted.added_energy_ev_per_h;
            self.chemical_stage_impl(&mut s,dt,counter,Some(birth),chemical_budget)?;
        }else{
            self.inject(&mut s, dt)?;
            self.chemical_stage_impl(&mut s,dt,counter,None,chemical_budget)?;
        }
        self.geometry_map(&mut s, to)?;
        self.validate(&s, 1e-8)?;
        let (n0, u0) = self.residuals(old)?;
        let (n1, u1) = self.residuals(&s)?;
        if budget.is_some_and(|b|(u1-u0).abs()>b){return Err(err("AXBI_COVARIANT_TENTATIVE_BUDGET"));}
        if (n1 - n0).abs() > 1e-10 * s.ledgers.source_n.max(1.0)
            || (u1 - u0).abs() > 1e-10 * s.ledgers.source_u.max(1.0)
        {
            return Err(err("AXBI_STEP_LEDGER"));
        }
        Ok(s)
    }
    pub fn validate(&self, s: &DriverState, tolerance: f64) -> Result<(), ForwardError> {
        if self.transport.general_history().is_some(){
            if (self.config.ff_balance_mode==3)!=s.ff_spectrum.is_some(){return Err(err("GENERAL_FF_STATE"))}
            self.ff_spectral_energy(s)?;
            if s.cooling_ev.iter().chain([&s.ff_temp_ev_k,&s.ff_abs_ev]).any(|v|!v.is_finite()||*v<0.) ||
            (s.cooling_ev.iter().sum::<f64>()-s.ledgers.escaped_u).abs()>1e-11*s.ledgers.escaped_u.max(1e-300)
            {return Err(err("GENERAL_COOLING_LEDGER"))}
        }
        let eos = s
            .gas
            .eos(self.n_h0_cm3 / s.a.powi(3), self.n_he0_cm3 / s.a.powi(3))?;
        AxbiProvider.rates(eos.temperature_k)?;
        let geometry = self.background.point_at_scale(s.a)?.geometry()?;
        self.inventory_with_geometry(s, &geometry)?;
        // Active support membership is checked at the actual endpoint, not during
        // inventory evaluation across a geometry change.
        if let Some(p)=&s.heii_above{
            let rays=self.transport.ray_geometry(&geometry)?;
            for j in 0..self.transport.cell_count(){
                let scale=rays[j/self.energies.len()].scale;
                let t=54.42;let tol=16.*f64::EPSILON*t;
                if (s.photons[j]>0.&&s.photon_support_hi[j]*scale>t+tol)
                    || (p.number[j]>0.&&p.support_lo[j]*scale<t-tol){return Err(err("AXBI_HEII_ENDPOINT_SUPPORT"))}
            }
        }
        if let Some(p)=&s.hei_middle{
            let rays=self.transport.ray_geometry(&geometry)?;
            for j in 0..self.transport.cell_count(){
                let scale=rays[j/self.energies.len()].scale;
                let lo=24.59;let hi=54.42;let tol=16.*f64::EPSILON*hi;
                if (s.photons[j]>0.&&s.photon_support_hi[j]*scale>lo+tol)
                    || (p.number[j]>0.&&(p.support_lo[j]*scale<lo-tol || p.support_hi[j]*scale>hi+tol)){return Err(err("AXBI_HEI_ENDPOINT_SUPPORT"))}
            }
        }
        if let Some(p)=&s.hi_below{
            let rays=self.transport.ray_geometry(&geometry)?;
            for j in 0..self.transport.cell_count(){
                let scale=rays[j/self.energies.len()].scale;let t=13.6;let tol=16.*f64::EPSILON*t;
                if (p.number[j]>0.&&p.support_hi[j]*scale>t+tol)
                    || (s.photons[j]>0.&&s.photon_support_lo[j]*scale<t-tol){return Err(err("AXBI_HI_REACTIVE_ENDPOINT_SUPPORT"))}
            }
        }
        for &n in &s.photons {
            if f(n)? < 0.0 {
                return Err(err("AXBI_STOCK_NEGATIVE"));
            }
        }
        let (n, u) = self.residuals(s)?;
        if n.abs() > tolerance * s.ledgers.source_n.max(1.0)
            || u.abs() > tolerance * s.ledgers.source_u.max(1.0)
        {
            return Err(err("AXBI_CUMULATIVE_LEDGER"));
        }
        let moments = self.moments(s)?;
        if self.transport.general_history().is_some(){
            let p=self.general_moments(s)?;
            if p.flux.iter().any(|v|v.abs()>1e-12*p.energy.max(1e-30)) || (p.pressure[0][0]+p.pressure[1][1]+p.pressure[2][2]-p.energy).abs()>1e-12*p.energy.max(1e-30){return Err(err("GENERAL_MOMENT_LEDGER"))}
        }
        if moments[1].abs() > 1e-12 * moments[0].max(1e-30) {
            return Err(err("AXBI_PARITY"));
        }
        Ok(())
    }
    fn shape_components(
        &self,
        full: &DriverState,
        half: &DriverState,
    ) -> Result<ErrorComponents, ForwardError> {
        self.transport.validate_state(&self.photon_state(full))?;
        self.transport.validate_state(&self.photon_state(half))?;
        let geometry = self.background.point_at_scale(half.a)?.geometry()?;
        self.validate_inactive(full, &geometry)?;
        self.validate_inactive(half, &geometry)?;
        if full.a!=half.a{return Err(err("AXBI_ERROR_CLOCK_MISMATCH"));}
        let mut gas=[0.;4];
        for i in 0..3 {
            gas[i]=(full.gas.fractions[i]-half.gas.fractions[i]).abs()/half.gas.fractions[i].abs().max(1e-5);
        }
        let w=w_erg_per_h_to_ev(half.gas.w_erg_per_h)?;
        gas[3]=(w_erg_per_h_to_ev(full.gas.w_erg_per_h)?-w).abs()/w.abs().max(1e-6);
        let (n, u) = self.photon_inventory(half);
        if full.photons.len() != half.photons.len()
            || full.photon_energy_ref.len() != half.photon_energy_ref.len()
        {
            return Err(err("AXBI_PHOTON_SHAPE"));
        }
        let mut dn = full
            .photons
            .iter()
            .zip(&half.photons)
            .zip(
                full.photon_inactive_number
                    .iter()
                    .zip(&half.photon_inactive_number),
            )
            .map(|((a, b), (pa, pb))| (a - b).abs() + (pa - pb).abs())
            .sum::<f64>();
        self.validate_heii_mode(full)?;self.validate_heii_mode(half)?;
        if let (Some(a),Some(b))=(&full.heii_above,&half.heii_above){
            dn+=a.number.iter().zip(&b.number).map(|(a,b)|(a-b).abs()).sum::<f64>();
        }
        if let (Some(a),Some(b))=(&full.hei_middle,&half.hei_middle){dn+=a.number.iter().zip(&b.number).map(|(a,b)|(a-b).abs()).sum::<f64>();}
        if let (Some(a),Some(b))=(&full.hi_below,&half.hi_below){dn+=a.number.iter().zip(&b.number).map(|(a,b)|(a-b).abs()).sum::<f64>();}
        let mut du = 0.0;
        let ne = self.energies.len();
        let rays = self.transport.ray_geometry(&geometry)?;
        for (k, ray) in rays.iter().enumerate() {
            for i in 0..ne {
                let j = k * ne + i;
                du += ((full.photon_energy_ref[j] - half.photon_energy_ref[j]).abs()
                    + (full.photon_inactive_energy_ref[j] - half.photon_inactive_energy_ref[j])
                        .abs())
                    * ray.scale;
                if let (Some(a),Some(b))=(&full.heii_above,&half.heii_above){du+=(a.energy_ref[j]-b.energy_ref[j]).abs()*ray.scale;}
                if let (Some(a),Some(b))=(&full.hei_middle,&half.hei_middle){du+=(a.energy_ref[j]-b.energy_ref[j]).abs()*ray.scale;}
                if let (Some(a),Some(b))=(&full.hi_below,&half.hi_below){du+=(a.energy_ref[j]-b.energy_ref[j]).abs()*ray.scale;}
            }
        }
        let r=ErrorComponents{gas,shape_n:f(dn/n.max(1e-8))?,shape_u:f(du/u.max(1e-8))?,pool_n:0.,pool_u:0.,gamma:[0.;3],heat:[0.;3]};
        Ok(r)
    }
    pub fn error_metric(&self,full:&DriverState,half:&DriverState)->Result<f64,ForwardError>{
        Ok(self.shape_components(full,half)?.legacy_metric())
    }
    /// Additional endpoint rate observables on exactly the same geometry.
    /// Separate active/passive total inventories, not per-cell L1. Floors
    /// refer to 1e-8 photons/H at a reference cross section 1e-17 cm^2
    /// and a 1 eV excess scale. These are diagnostic choices, not an
    /// established global error bound.
    pub fn error_components(&self,full:&DriverState,half:&DriverState)->Result<ErrorComponents,ForwardError>{
        let mut out=self.shape_components(full,half)?;
        let p=self.photon_pool_inventory(full)?;let q=self.photon_pool_inventory(half)?;
        out.pool_n=((p[0]-q[0]).abs()+(p[2]-q[2]).abs())/(q[0]+q[2]).max(1e-8);
        out.pool_u=((p[1]-q[1]).abs()+(p[3]-q[3]).abs())/(q[1]+q[3]).max(1e-8);
        let nh=self.n_h0_cm3/half.a.powi(3);
        let c=HHeModel::controlled_fixture();
        let a=self.endpoint_photo(full)?;let b=self.endpoint_photo(half)?;
        let floor=c.c_cm_s*nh*1e-17*1e-8;
        for i in 0..3{
            out.gamma[i]=f((a.gamma_s[i]-b.gamma_s[i]).abs()/b.gamma_s[i].abs().max(floor))?;
            out.heat[i]=f((a.heat_erg_per_absorber_s[i]-b.heat_erg_per_absorber_s[i]).abs()/b.heat_erg_per_absorber_s[i].abs().max(floor*c.ev_erg))?;
        }
        Ok(out)
    }
    pub fn probe_step(&self,s:&DriverState,h:f64)->Result<StepProbe,ForwardError>{
        if !h.is_finite()||h<=0.{return Err(err("AXBI_PROBE_STEP"))}
        let to=(s.a*h.exp()).min(1./(1.+self.config.end_zbar));
        if to<=s.a{return Err(err("AXBI_PROBE_STEP"))}
        let mid=(s.a*to).sqrt();let mut rhs=0;
        let full=self.tentative(s,to,&mut rhs)?;
        let first=self.tentative(s,mid,&mut rhs)?;
        let half=self.tentative(&first,to,&mut rhs)?;
        let components=self.error_components(&full,&half)?;
        Ok(StepProbe{full,half,components,rhs})
    }
    /// Error estimator is nonmonotone in the stiff transient. Explicitly
    /// test a finite set of larger candidates rather than infer their error
    /// from a failed smaller trial. Each candidate retains all original
    /// gates and additionally passes endpoint gamma/heat/pool checks.
    fn search_step(&self,s:&mut DriverState)->Result<bool,ForwardError>{
        if s.accepted>=self.config.max_steps||s.attempts>=self.config.max_attempts{return Err(err("AXBI_STEP_CAP"))}
        let end=1./(1.+self.config.end_zbar);if s.a==end{return Ok(true)}
        let h=s.next_dln_a;
        let mut candidates=vec![h];
        if s.accepted%32==0&&s.consecutive_rejects==0{
            candidates=vec![(128.*h).min(0.005),(32.*h).min(0.005),(8.*h).min(0.005),(2.*h).min(0.005),h];
            candidates.dedup();
        }
        let mut last=None;
        for step in candidates{
            let to=(s.a*step.exp()).min(end);if to<=s.a{return Err(err("AXBI_SEARCH_STEP"))}
            let mid=(s.a*to).sqrt();
            let mut rhs=s.rhs_evaluations;let mut attempts=s.attempts;
            let result=(||{
                let mut trial=|old:&DriverState,a:f64|{
                    if attempts>=self.config.max_attempts{return Err(err("AXBI_TENTATIVE_CAP"))}
                    attempts+=1;self.tentative(old,a,&mut rhs)
                };
                let full=trial(s,to)?;let first=trial(s,mid)?;let half=trial(&first,to)?;
                let e=self.error_components(&full,&half)?;
                Ok::<_,ForwardError>((half,e.legacy_metric().max(e.rate_metric())))
            })();
            s.rhs_evaluations=rhs;s.attempts=attempts;s.comparisons+=1;
            match result{
                Ok((mut next,e)) if e<self.config.local_target&&e<2e-4=>{
                    next.accepted=s.accepted+1;next.attempts=s.attempts;next.comparisons=s.comparisons;next.rejects=s.rejects;
                    next.rhs_evaluations=rhs;next.consecutive_rejects=0;next.last_error=e;
                    next.next_dln_a=if e<self.config.local_target*0.25{(2.*step).min(0.005)}else{step};
                    next.wall_elapsed_s=s.wall_elapsed_s;*s=next;return Ok(true)
                }
                Ok((_,e))=>{s.last_error=e;last=None;}
                Err(e)=>{last=Some(e);}
            }
            s.rejects+=1;
        }
        s.consecutive_rejects+=1;s.next_dln_a*=0.5;
        if let Some(e)=last{return Err(e)}
        Ok(false)
    }
    pub fn adaptive_step(&self, s: &mut DriverState) -> Result<bool, ForwardError> {
        if self.config.nonmonotone_search{return self.search_step(s)}
        if s.accepted >= self.config.max_steps || s.attempts >= self.config.max_attempts {
            return Err(err("AXBI_STEP_CAP"));
        }
        let endpoint = 1.0 / (1.0 + self.config.end_zbar);
        if s.a == endpoint {
            return Ok(true);
        }
        let to = (s.a * s.next_dln_a.exp()).min(endpoint);
        let mid = (s.a * to).sqrt();
        let mut counter = s.rhs_evaluations;
        let mut trial_starts = s.attempts;
        s.comparisons += 1;
        let result = (|| {
            let mut launch = |old: &DriverState, endpoint: f64| {
                if trial_starts >= self.config.max_attempts {
                    return Err(err("AXBI_TENTATIVE_CAP"));
                }
                trial_starts += 1;
                self.tentative(old, endpoint, &mut counter)
            };
            let full = launch(s, to)?;
            let first = launch(s, mid)?;
            let half = launch(&first, to)?;
            let metric = self.error_metric(&full, &half)?;
            Ok::<_, ForwardError>((half, metric))
        })();
        s.rhs_evaluations = counter;
        s.attempts = trial_starts;
        match result {
            Ok((mut next, e)) if e < self.config.local_target && e < 2e-4 => {
                next.accepted = s.accepted + 1;
                next.attempts = s.attempts;
                next.comparisons = s.comparisons;
                next.rejects = s.rejects;
                next.rhs_evaluations = counter;
                next.consecutive_rejects = 0;
                next.last_error = e;
                next.next_dln_a = if e < self.config.local_target * 0.25 {
                    (s.next_dln_a * 2.0).min(0.005)
                } else {
                    s.next_dln_a
                };
                next.wall_elapsed_s = s.wall_elapsed_s;
                *s = next;
                Ok(true)
            }
            outcome => {
                if let Ok((_, metric)) = &outcome {
                    s.last_error = *metric;
                }
                s.rejects += 1;
                s.consecutive_rejects += 1;
                s.next_dln_a *= 0.5;
                if let Err(e) = outcome {
                    return Err(e);
                }
                Ok(false)
            }
        }
    }
    pub fn moments(&self, s: &DriverState) -> Result<[f64; 3], ForwardError> {
        let gref = self.background.point_at_scale(1.0 / 21.0)?.geometry()?;
        let current = self.background.point_at_scale(s.a)?.geometry()?;
        self.moments_with_geometry(s, &gref, &current)
    }
    fn moments_with_geometry(
        &self,
        s: &DriverState,
        _reference: &GeometrySnapshot,
        current: &GeometrySnapshot,
    ) -> Result<[f64; 3], ForwardError> {
        let mut moments = [0.0; 3];
        let ne = self.energies.len();
        let rays = self.transport.ray_geometry(current)?;
        for (k, ray) in rays.iter().enumerate() {
            let mu = ray.mu;
            for i in 0..ne {
                let j = k * ne + i;
                let u = (s.photon_energy_ref[j] + s.photon_inactive_energy_ref[j]+s.heii_above.as_ref().map_or(0.,|p|p.energy_ref[j])+s.hei_middle.as_ref().map_or(0.,|p|p.energy_ref[j])+s.hi_below.as_ref().map_or(0.,|p|p.energy_ref[j])) * ray.scale;
                moments[0] += u;
                moments[1] += u * mu;
                moments[2] += u * (3.0 * mu * mu - 1.0) / 2.0;
            }
        }
        Ok(moments)
    }
}
fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Result<[f64; 4], ForwardError> {
    for k in 0..4 {
        let pivot = (k..4)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        if a[pivot][k].abs() < 1e-30 || !a[pivot][k].is_finite() {
            return Err(err("AXBI_SINGULAR_JACOBIAN"));
        }
        a.swap(k, pivot);
        b.swap(k, pivot);
        for i in k + 1..4 {
            let factor = a[i][k] / a[k][k];
            for j in k..4 {
                a[i][j] -= factor * a[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    let mut x = [0.0; 4];
    for i in (0..4).rev() {
        x[i] = f((b[i] - (i + 1..4).map(|j| a[i][j] * x[j]).sum::<f64>()) / a[i][i])?;
    }
    Ok(x)
}

/// Compiled source bytes; checked exactly with the saved record on resume.
/// This is a reproducibility binding, not an adversarial seal.
pub fn compiled_identity() -> String {
    [
        include_str!("axbi_covariant_driver.rs"),
        include_str!("axbi_covariant_transport.rs"),
        include_str!("general_history.rs"),
        include_str!("external_controller.rs"),
        include_str!("general_angular.rs"),
        include_str!("general_ray.rs"),
        include_str!("axbi_heii_split.rs"),
        include_str!("axbi_multithreshold.rs"),
        include_str!("axbi_reactive_bands.rs"),
        include_str!("axbi_parallel.rs"),
        include_str!("../../../research/flrw_jacobian_columns_20261016/CONTRACT.json"),
        include_str!("axbi_q_closure.rs"),
        include_str!("axbi_background.rs"),
        include_str!("axbi_sources.rs"),
        include_str!("axbi_rates.rs"),
        include_str!("igm_rates.rs"),
        include_str!("igm_thermal.rs"),
        include_str!("ff_balance.rs"),
        include_str!("spectral_ff.rs"),
        include_str!("../../../research/r118c3b_ff_balance/gauntff.dat"),
        include_str!("igm_state.rs"),
        include_str!("igm_background.rs"),
        include_str!("atomic_provider.rs"),
        include_str!("bianchi_i.rs"),
        include_str!("hhe_events.rs"),
        include_str!("../examples/axbi_covariant_recovered.rs"),
        include_str!("lib.rs"),
        include_str!("../Cargo.toml"),
        include_str!(
            "../../../docs/fastest_track_chat/REI-AXBI-GOAL-20261014/OUTPUT_CONTRACT.json"
        ),
        include_str!("../../../research/axbi_goal_20261014/scenario/SCENARIO_LOCK.json"),
        include_str!("../../../research/axbi_goal_20261014/scenario/AX05_NUMERICAL_CONTRACT.md"),
        include_str!("../../../research/flrw_covariant_transport_20261015/NATIVE_CONTRACT.md"),
        include_str!(
            "../../../research/flrw_covariant_transport_20261015/INACTIVE_POOL_CONTRACT.md"
        ),
        include_str!("../../../research/flrw_covariant_transport_20261015/HPC_CONTRACT.md"),
        include_str!(
            "../../../research/flrw_covariant_transport_20261015/BACKGROUND_CACHE_CONTRACT.md"
        ),
        include_str!(
            "../../../research/flrw_covariant_transport_20261015/OUTPUT_ALLOCATION_005_CONTRACT.md"
        ),
    ]
    .join("\nAXBI_SOURCE_BOUNDARY\n")
}
fn ledger_values(l: &Ledgers) -> Vec<f64> {
    let mut v = vec![
        l.source_n,
        l.source_u,
        l.absorbed_n,
        l.escaped_u,
        l.boundary_n,
        l.boundary_u,
        l.thermal_work,
        l.photon_work,
        l.cmb_input,
        l.dr_events,
        l.ce_cap_ev,
        l.excluded_dr_ev,
    ];
    for a in [l.rr_events, l.ci_events, l.photo_events, l.ci_floor_events] {
        v.extend(a);
    }
    v
}
fn ledger_from(v: &[f64]) -> Result<Ledgers, ForwardError> {
    if v.len() != 24 {
        return Err(err("AXBI_CHECKPOINT_LEDGER"));
    }
    for &x in v {
        f(x)?;
    }
    let array = |i| [v[i], v[i + 1], v[i + 2]];
    Ok(Ledgers {
        source_n: v[0],
        source_u: v[1],
        absorbed_n: v[2],
        escaped_u: v[3],
        boundary_n: v[4],
        boundary_u: v[5],
        thermal_work: v[6],
        photon_work: v[7],
        cmb_input: v[8],
        dr_events: v[9],
        ce_cap_ev: v[10],
        excluded_dr_ev: v[11],
        rr_events: array(12),
        ci_events: array(15),
        photo_events: array(18),
        ci_floor_events: array(21),
    })
}
fn list(v: &[f64]) -> String {
    v.iter()
        .map(|x| format!("{x:.17e}"))
        .collect::<Vec<_>>()
        .join(" ")
}
fn parse_list(s: &str) -> Result<Vec<f64>, ForwardError> {
    s.split_whitespace()
        .map(|t| {
            t.parse::<f64>()
                .map_err(|_| err("AXBI_CHECKPOINT_FORMAT"))
                .and_then(f)
        })
        .collect()
}
impl Driver {
    fn checkpoint_text(&self, s: &DriverState) -> Result<String, ForwardError> {

        self.transport.validate_state(&self.photon_state(s))?;
        let p = self.background.point_at_scale(s.a)?;
        self.validate_inactive(s, &p.geometry()?)?;
        self.validate_heii_mode(s)?;
        let mut text = format!(
            "AXBI_CHECKPOINT_V4\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n",
            list(&[
                s.a,
                p.time_s,
                p.b,
                s.gas.fractions[0],
                s.gas.fractions[1],
                s.gas.fractions[2],
                s.gas.w_erg_per_h,
                s.next_dln_a,
                s.max_newton_residual,
                s.last_error,
                s.wall_elapsed_s
            ]),
            [
                s.accepted,
                s.attempts,
                s.rejects,
                s.consecutive_rejects,
                s.rhs_evaluations,
                s.comparisons
            ]
            .iter()
            .map(|n| n.to_string())
            .collect::<Vec<_>>()
            .join(" "),
            list(&ledger_values(&s.ledgers)),
            list(&s.photons),
            list(&s.photon_energy_ref),
            list(&s.photon_support_lo),
            list(&s.photon_support_hi),
            list(&s.photon_inactive_number),
            list(&s.photon_inactive_energy_ref),
            list(&[self.initial_energy])
        );
        if let Some(p)=&s.heii_above{
            text=text.replacen("AXBI_CHECKPOINT_V4","AXBI_CHECKPOINT_V5",1);
            for v in [&p.number,&p.energy_ref,&p.support_lo,&p.support_hi]{text.push_str(&list(v));text.push('\n');}
        }
        if let Some(p)=&s.hei_middle{
            text=text.replacen("AXBI_CHECKPOINT_V5","AXBI_CHECKPOINT_V6",1);
            for v in [&p.number,&p.energy_ref,&p.support_lo,&p.support_hi]{text.push_str(&list(v));text.push('\n');}
        }
        if let Some(p)=&s.hi_below{
            text=text.replacen("AXBI_CHECKPOINT_V6","AXBI_CHECKPOINT_V7",1);
            for v in [&p.number,&p.energy_ref,&p.support_lo,&p.support_hi]{text.push_str(&list(v));text.push('\n');}
        }
        if let Some(h)=self.transport.general_history(){
            self.validate(s,1e-8)?;
            if s.a!=h.interval()[1]{return Err(err("GENERAL_CHECKPOINT_NOT_ACCEPTED_ENDPOINT"))}
            text=text.replacen("AXBI_CHECKPOINT_V7","AXBI_CHECKPOINT_V11_GENERAL",1);
            let mut cooling=s.cooling_ev.to_vec();cooling.push(s.ff_temp_ev_k);cooling.push(s.ff_abs_ev);
            let ff=s.ff_spectrum.as_ref().map_or_else(||"NONE".into(),|p|p.distortion().iter().map(|x|format!("{:016x}",x.to_bits())).collect::<Vec<_>>().join(" "));
            text.push_str(&format!("{:?}\n{}\n{}\n{}\n{}\nGENERAL_SOURCE_IDENTITY\n{}",self.config,h.registry_identity(),h.interval_identity(),list(&cooling),ff,compiled_identity()));
        }
        Ok(text)
    }
    pub fn save_checkpoint(&self, path: &Path, s: &DriverState) -> Result<(), ForwardError> {
        let text = self.checkpoint_text(s)?;
        write_checkpoint(path, &text)
    }
    pub fn save_checkpoint_budget(
        &self,
        out: &Path,
        path: &Path,
        s: &DriverState,
    ) -> Result<(), ForwardError> {
        let text = self.checkpoint_text(s)?;
        // Existing destination remains during temporary write: include both.
        guard_output_bytes_with_limit(
            out,
            text.len() as u64,
            self.config.scientific_output_budget_bytes()?,
        )?;
        write_checkpoint(path, &text)
    }
    /// Restore into a freshly constructed driver with exactly the same
    /// canonical registry/configuration. A rejected load is transactional.
    pub fn restore_general_checkpoint(&mut self,path:&Path)->Result<DriverState,ForwardError>{
        let text=fs::read_to_string(path).map_err(ioerr)?;
        let (head,ident)=text.split_once("\nGENERAL_SOURCE_IDENTITY\n").ok_or(err("GENERAL_CHECKPOINT_SOURCE"))?;
        if ident!=compiled_identity(){return Err(err("GENERAL_CHECKPOINT_SOURCE"))}
        let lines=head.lines().collect::<Vec<_>>();
        if lines.len()!=28||lines[0]!="AXBI_CHECKPOINT_V11_GENERAL"||lines[23]!=format!("{:?}",self.config){return Err(err("GENERAL_CHECKPOINT_CONFIG"))}
        let old=self.transport.general_history().ok_or(err("GENERAL_CHECKPOINT_MODE"))?.clone();
        let mut restored=old.clone();restored.restore_interval(lines[24],lines[25])?;
        self.transport.restore_general_history(restored);
        let res=self.read_checkpoint_text(&text);
        if res.is_err(){self.transport.restore_general_history(old);}
        res
    }
    pub fn read_checkpoint(&self,path:&Path)->Result<DriverState,ForwardError>{
        let text=fs::read_to_string(path).map_err(ioerr)?;
        self.read_checkpoint_text(&text)
    }
    fn read_checkpoint_text(&self,text:&str)->Result<DriverState,ForwardError>{
        let general=self.transport.general_history();
        let mut cooling=[0.;10];let mut ff_spectrum=None;
        let body=if let Some(h)=general{
            let (head,ident)=text.split_once("\nGENERAL_SOURCE_IDENTITY\n").ok_or(err("GENERAL_CHECKPOINT_SOURCE"))?;
            let lines=head.lines().collect::<Vec<_>>();
            if ident!=compiled_identity()||lines.len()!=28||lines[23]!=format!("{:?}",self.config)||lines[24]!=h.registry_identity()||lines[25]!=h.interval_identity(){return Err(err("GENERAL_CHECKPOINT_IDENTITY"))}
            cooling=parse_list(lines[26])?.try_into().map_err(|_|err("GENERAL_COOLING_CHECKPOINT"))?;
            if self.config.ff_balance_mode==3{
                let mut sp=crate::spectral_ff::SpectralFf::new(1e-10,60.,128)?;
                let d=lines[27].split_whitespace().map(|x|u64::from_str_radix(x,16).map(f64::from_bits).map_err(|_|err("GENERAL_FF_CHECKPOINT"))).collect::<Result<Vec<_>,_>>()?;
                sp.restore_distortion(&d)?;ff_spectrum=Some(sp);
            }else if lines[27]!="NONE"{return Err(err("GENERAL_FF_CHECKPOINT"))}
            lines[..23].join("\n")
        }else{text.to_string()};
        let lines=body.lines().collect::<Vec<_>>();
        let (version,len)=if general.is_some(){("AXBI_CHECKPOINT_V11_GENERAL",23)}else if self.config.reactive_hi{("AXBI_CHECKPOINT_V7",23)}else if self.config.hei_split{("AXBI_CHECKPOINT_V6",19)}else if self.config.heii_split{("AXBI_CHECKPOINT_V5",15)}else{("AXBI_CHECKPOINT_V4",11)};
        if lines.len()!=len || lines[0]!=version {
            return Err(err("AXBI_CHECKPOINT_VERSION"));
        }
        let v = parse_list(lines[1])?;
        let counts = lines[2]
            .split_whitespace()
            .map(|s| s.parse::<usize>().map_err(|_| err("AXBI_CHECKPOINT_COUNT")))
            .collect::<Result<Vec<_>, _>>()?;
        let l = ledger_from(&parse_list(lines[3])?)?;
        let photons = parse_list(lines[4])?;
        let photon_energy_ref = parse_list(lines[5])?;
        let photon_support_lo = parse_list(lines[6])?;
        let photon_support_hi = parse_list(lines[7])?;
        let photon_inactive_number = parse_list(lines[8])?;
        let photon_inactive_energy_ref = parse_list(lines[9])?;
        let initial = parse_list(lines[10])?;
        if v.len() != 11
            || counts.len() != 6
            || photons.len() != self.energies.len() * self.source.angular_cells.len()
            || initial != vec![self.initial_energy]
        {
            return Err(err("AXBI_CHECKPOINT_SHAPE_OR_INITIAL"));
        }
        let p = self.background.point_at_scale(v[0])?;
        if p.time_s != v[1] || p.b != v[2] || !(1e-10..=0.005).contains(&v[7]) || v[10] < 0.0 {
            return Err(err("AXBI_CHECKPOINT_CLOCK_OR_STEP"));
        }
        let heii_above=if self.config.heii_split{Some(PhotonState{number:parse_list(lines[11])?,energy_ref:parse_list(lines[12])?,support_lo:parse_list(lines[13])?,support_hi:parse_list(lines[14])?})}else{None};
        let hei_middle=if self.config.hei_split{Some(PhotonState{number:parse_list(lines[15])?,energy_ref:parse_list(lines[16])?,support_lo:parse_list(lines[17])?,support_hi:parse_list(lines[18])?})}else{None};
        let hi_below=if self.config.reactive_hi{Some(PhotonState{number:parse_list(lines[19])?,energy_ref:parse_list(lines[20])?,support_lo:parse_list(lines[21])?,support_hi:parse_list(lines[22])?})}else{None};
        let state = DriverState {
            a: v[0],
            gas: IgmGasState::new([v[3], v[4], v[5]], v[6])?,
            photons,
            photon_energy_ref,
            photon_support_lo,
            photon_support_hi,
            heii_above,hei_middle,hi_below,
            photon_inactive_number,
            photon_inactive_energy_ref,
            ledgers: l,
            cooling_ev:cooling[..8].try_into().unwrap(),ff_temp_ev_k:cooling[8],ff_abs_ev:cooling[9],ff_spectrum,
            next_dln_a: v[7],
            max_newton_residual: v[8],
            last_error: v[9],
            wall_elapsed_s: v[10],
            accepted: counts[0],
            attempts: counts[1],
            rejects: counts[2],
            consecutive_rejects: counts[3],
            rhs_evaluations: counts[4],
            comparisons: counts[5],
        };
        if general.is_some_and(|h|state.a!=h.interval()[1]){return Err(err("GENERAL_CHECKPOINT_NOT_ACCEPTED_ENDPOINT"))}
        self.validate(&state, 1e-8)?;
        Ok(state)
    }
    pub fn output_row(
        &self,
        s: &DriverState,
        case: &str,
        history: &mut impl Write,
        abundances: &mut impl Write,
        spectra: &mut impl Write,
        ledgers: &mut impl Write,
        feedback: &mut impl Write,
    ) -> Result<(), ForwardError> {
        let p = self.background.point_at_scale(s.a)?;
        let nh = self.n_h0_cm3 / s.a.powi(3);
        let nhe = self.n_he0_cm3 / s.a.powi(3);
        let eos = s.gas.eos(nh, nhe)?;
        let [x, y, z] = s.gas.fractions;
        let gr = self.background.point_at_scale(1.0 / 21.0)?.geometry()?;
        let g = p.geometry()?;
        let m = self.moments_with_geometry(s, &gr, &g)?;
        let (n, u) = self.photon_inventory(s);
        let c = HHeModel::controlled_fixture();
        let ne = self.energies.len();
        // Zero-duration backward Euler leaves photons untouched and yields the
        // instantaneous photo rates using actual local energies and supports.
        let gamma=self.endpoint_photo(s)?.gamma_s;
        writeln!(
            history,
            "{case},{},{},{},{},{},{},{},{},{x},{y},{z},{nh},{},{},{},{},{},{n},{u},{},{},{},{},{}",
            self.config.q_ref,
            p.sigma,
            p.time_s,
            s.a,
            1.0 / s.a - 1.0,
            p.b,
            p.h_per_s,
            p.s_per_s,
            eos.electron_density_cm3,
            eos.temperature_k,
            gamma[0],
            gamma[1],
            gamma[2],
            m[0],
            m[1],
            m[2],
            1.0 - x,
            1.0 - y - z
        )
        .map_err(ioerr)?;
        let nb = nh + 4.0 * nhe;
        for (id, a, z_nuc, charge, density, fraction) in [
            ("H_I", 1, 1, 0, nh * (1.0 - x), 1.0 - x),
            ("H_II", 1, 1, 1, nh * x, x),
            ("He_I", 4, 2, 0, nhe * (1.0 - y - z), 1.0 - y - z),
            ("He_II", 4, 2, 1, nhe * y, y),
            ("He_III", 4, 2, 2, nhe * z, z),
        ] {
            writeln!(abundances,"{case},{},{},{},{},{id},{a},{z_nuc},{charge},{density},{fraction},{},,BASELINE_H_HE_CHARGE_AND_BARYON_V1",p.time_s,1.0/s.a-1.0,eos.temperature_k,2.7255/s.a,density/nb).map_err(ioerr)?;
        }
        writeln!(
            abundances,
            "{case},{},{},{},{},electron,0,,-1,{},,{}, {},BASELINE_H_HE_CHARGE_AND_BARYON_V1",
            p.time_s,
            1.0 / s.a - 1.0,
            eos.temperature_k,
            2.7255 / s.a,
            eos.electron_density_cm3,
            eos.electron_density_cm3 / nb,
            eos.electron_density_cm3 / nh
        )
        .map_err(ioerr)?;
        let rays = self.transport.ray_geometry(&g)?;
        let primary=self.photon_state(s);
        let diagnostic=if let Some(p)=&s.heii_above{self.transport.merge_heii_states(&primary,p)?}else{primary};
        let diagnostic=if let Some(p)=&s.hei_middle{self.transport.merge_heii_states(&diagnostic,p)?}else{diagnostic};
        let diagnostic=if let Some(p)=&s.hi_below{self.transport.merge_heii_states(&diagnostic,p)?}else{diagnostic};
        for (k, ray) in rays.iter().enumerate() {
            let mu = ray.mu;
            for i in 0..ne {
                let j = k * ne + i;
                let stock = diagnostic.number[j] + s.photon_inactive_number[j];
                let mut lo = diagnostic.support_lo[j] * ray.scale;
                let mut hi = diagnostic.support_hi[j] * ray.scale;
                if s.photon_inactive_number[j] > 0.0 {
                    let plo = self.transport.edges()[i] * ray.scale;
                    let phi = (self.transport.edges()[i + 1] * ray.scale).min(13.6);
                    lo = if diagnostic.number[j] == 0.0 {
                        plo
                    } else {
                        lo.min(plo)
                    };
                    hi = hi.max(phi);
                }
                let energy = (diagnostic.energy_ref[j] + s.photon_inactive_energy_ref[j]) * ray.scale;
                writeln!(
                    spectra,
                    "{case},{},{},{},{},{},{lo},{hi},{mu},{},{stock},{energy}",
                    self.config.q_ref,
                    p.sigma,
                    p.time_s,
                    s.a,
                    1.0 / s.a - 1.0,
                    4.0 * std::f64::consts::PI * ray.angular_weight
                )
                .map_err(ioerr)?;
            }
        }
        let (nr, ur) = self.residuals(s)?;
        for (name, residual, tol) in [
            ("photon_count", nr, 1e-8 * s.ledgers.source_n.max(1.0)),
            (
                "augmented_energy_eV_per_H",
                ur,
                1e-8 * s.ledgers.source_u.max(1.0),
            ),
            ("J1_eV_per_H", m[1], 1e-12 * m[0].max(1e-30)),
        ] {
            writeln!(
                ledgers,
                "{case},{},{name},{residual},{tol},{}",
                p.time_s,
                if residual.abs() <= tol {
                    "PASS"
                } else {
                    "FAIL"
                }
            )
            .map_err(ioerr)?;
        }
        let pools = self.pool_inventory_with_geometry(s, &g)?;
        for (name, value) in [
            ("active_photon_N_per_H", pools[0]),
            ("active_photon_U_eV_per_H", pools[1]),
            ("inactive_photon_N_per_H", pools[2]),
            ("inactive_photon_U_eV_per_H", pools[3]),
            ("source_N_per_H", s.ledgers.source_n),
            ("source_U_eV_per_H", s.ledgers.source_u),
            ("absorbed_N_per_H", s.ledgers.absorbed_n),
            ("escape_U_eV_per_H", s.ledgers.escaped_u),
            ("boundary_N_per_H", s.ledgers.boundary_n),
            ("boundary_U_eV_per_H", s.ledgers.boundary_u),
            ("thermal_work_eV_per_H", s.ledgers.thermal_work),
            ("photon_work_eV_per_H", s.ledgers.photon_work),
            ("signed_CMB_input_eV_per_H", s.ledgers.cmb_input),
            ("DR_events_per_H", s.ledgers.dr_events),
            ("CE_cap_eV_per_H", s.ledgers.ce_cap_ev),
            ("excluded_DR_eV_per_H", s.ledgers.excluded_dr_ev),
        ] {
            writeln!(ledgers, "{case},{},{name},{value},,VALUE", p.time_s).map_err(ioerr)?;
        }
        for k in 0..3 {
            for (name, value) in [
                ("RR_events", s.ledgers.rr_events[k]),
                ("CI_events", s.ledgers.ci_events[k]),
                ("photo_events", s.ledgers.photo_events[k]),
                ("CI_floor_events", s.ledgers.ci_floor_events[k]),
            ] {
                writeln!(
                    ledgers,
                    "{case},{},{name}_{k}_per_H,{value},,VALUE",
                    p.time_s
                )
                .map_err(ioerr)?;
            }
        }
        let h0 = 67.4 * 1e5 / 3.0856775814913673e24;
        let g_si = 6.67430e-11;
        let c_si = 299792458.0;
        let coupling = 8.0 * std::f64::consts::PI * g_si / (3.0 * c_si * c_si);
        let eps_ref = h0 * h0 / coupling * 9.2e-5 / (1.0_f64 / 21.0).powi(4);
        let rad = isotropic_initial_radiation_moments(s.a, p.b, 1.0 / 21.0, 0.0, eps_ref, 4096)?;
        // erg/cm3 -> J/m3 is 0.1. eV/H -> erg/cm3 uses proper nH.
        let ion_stress = nh * m[2] * c.ev_erg * 0.1;
        let extra = nh * (m[0] * c.ev_erg + s.gas.w_erg_per_h) * 0.1
            + rad.signed_energy_correction_j_m3.abs();
        writeln!(
            feedback,
            "{case},{},{},{},{},{},{},{},{},{}",
            p.time_s,
            s.a,
            p.h_per_s,
            rad.pressure_anisotropy_j_m3,
            ion_stress,
            rad.signed_energy_correction_j_m3,
            extra,
            extra * coupling / p.h_flrw_per_s.powi(2),
            rad.pressure_anisotropy_j_m3 + ion_stress
        )
        .map_err(ioerr)?;
        Ok(())
    }
}
pub const SCIENCE_OUTPUT_BUDGET_BYTES: u64 = 224 * 1024 * 1024;
fn directory_bytes(out: &Path) -> Result<u64, ForwardError> {
    let mut total = 0_u64;
    for entry in fs::read_dir(out).map_err(ioerr)? {
        let entry = entry.map_err(ioerr)?;
        let metadata = entry.metadata().map_err(ioerr)?;
        let bytes = if metadata.is_dir() {
            directory_bytes(&entry.path())?
        } else {
            metadata.len()
        };
        total = total
            .checked_add(bytes)
            .ok_or(err("AXBI_OUTPUT_BYTES_OVERFLOW"))?;
    }
    Ok(total)
}
/// Legacy pilot guard:224MiB scientific and32MiB launcher. Driver methods
/// use their explicit stage allocation (full1920MiB plus128MiB).
/// Reject before any batch write; include nested raw/checkpoint directories.
pub fn guard_output_bytes(out: &Path, new_bytes: u64) -> Result<(), ForwardError> {
    guard_output_bytes_with_limit(out, new_bytes, SCIENCE_OUTPUT_BUDGET_BYTES)
}
/// The resource allocation is bound by DriverConfig; this guard has no role
/// in solver/model/tolerance selection.
pub fn guard_output_bytes_with_limit(
    out: &Path,
    new_bytes: u64,
    scientific_bytes: u64,
) -> Result<(), ForwardError> {
    if directory_bytes(out)?
        .checked_add(new_bytes)
        .ok_or(err("AXBI_OUTPUT_BYTES_OVERFLOW"))?
        > scientific_bytes
    {
        return Err(err("AXBI_OUTPUT_CAP"));
    }
    Ok(())
}
fn write_checkpoint(path: &Path, text: &str) -> Result<(), ForwardError> {
    let tmp = path.with_extension("tmp");
    fs::write(&tmp, text).map_err(ioerr)?;
    fs::rename(tmp, path).map_err(ioerr)
}
impl Driver {
    pub fn output_batch(
        &self,
        s: &DriverState,
        case: &str,
        out: &Path,
        save_spectrum: bool,
        h: &mut impl Write,
        a: &mut impl Write,
        p: &mut impl Write,
        l: &mut impl Write,
        fb: &mut impl Write,
    ) -> Result<(), ForwardError> {
        let (mut hv, mut av, mut pv, mut lv, mut fv) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        self.output_row(s, case, &mut hv, &mut av, &mut pv, &mut lv, &mut fv)?;
        let terminal_spectrum_reserve = if save_spectrum { 0 } else { pv.len() };
        if !save_spectrum {
            pv.clear();
        }
        h.flush().map_err(ioerr)?;
        a.flush().map_err(ioerr)?;
        p.flush().map_err(ioerr)?;
        l.flush().map_err(ioerr)?;
        fb.flush().map_err(ioerr)?;
        let bytes = hv.len() + av.len() + pv.len() + lv.len() + fv.len();
        // Reserve exact bytes for next snapshot plus atomic current checkpoint.
        let checkpoint_bytes = self.checkpoint_text(s)?.len();
        guard_output_bytes_with_limit(
            out,
            (bytes + terminal_spectrum_reserve + 2 * checkpoint_bytes) as u64,
            self.config.scientific_output_budget_bytes()?,
        )?;
        h.write_all(&hv).map_err(ioerr)?;
        a.write_all(&av).map_err(ioerr)?;
        p.write_all(&pv).map_err(ioerr)?;
        l.write_all(&lv).map_err(ioerr)?;
        fb.write_all(&fv).map_err(ioerr)?;
        Ok(())
    }
}
impl Driver {
    pub fn spectrum_due(
        &self,
        accepted: usize,
        seconds_since_checkpoint: f64,
        terminal: bool,
    ) -> bool {
        accepted == 0
            || accepted % self.config.spectra_every_accepted == 0
            || seconds_since_checkpoint >= 30.0
            || terminal
    }
    pub fn saved_spectrum_time(&self, out: &Path) -> Result<Option<f64>, ForwardError> {
        let text = fs::read_to_string(out.join("spectra.csv")).map_err(ioerr)?;
        let mut last = None;
        let mut rows = 0_usize;
        let full_rows = self.energies.len() * self.source.angular_cells.len();
        for line in text.lines().skip(1) {
            let t = line
                .split(',')
                .nth(3)
                .and_then(|x| x.parse::<f64>().ok())
                .ok_or(err("AXBI_SPECTRUM_TIME"))?;
            f(t)?;
            if Some(t) != last {
                if last.is_some() && rows != full_rows {
                    return Err(err("AXBI_SPECTRUM_SHAPE"));
                }
                if last.is_some_and(|previous| t <= previous) {
                    return Err(err("AXBI_SPECTRUM_ORDER"));
                }
                last = Some(t);
                rows = 0;
            }
            rows += 1;
        }
        if last.is_some() && rows != full_rows {
            return Err(err("AXBI_SPECTRUM_SHAPE"));
        }
        Ok(last)
    }
    /// A resume or controlled stop adds exactly one missing checkpoint-time
    /// full grid, never duplicates the main every-accepted-state tables.
    pub fn ensure_spectrum_snapshot(
        &self,
        s: &DriverState,
        case: &str,
        out: &Path,
        last: &mut Option<f64>,
        spectra: &mut impl Write,
    ) -> Result<bool, ForwardError> {
        let time = self.background.point_at_scale(s.a)?.time_s;
        if last.is_some_and(|t| t > time) {
            return Err(err("AXBI_SPECTRUM_AHEAD_CHECKPOINT"));
        }
        if *last == Some(time) {
            return Ok(false);
        }
        let mut pv = Vec::new();
        let (mut h, mut a, mut l, mut fb) = (
            std::io::sink(),
            std::io::sink(),
            std::io::sink(),
            std::io::sink(),
        );
        self.output_row(s, case, &mut h, &mut a, &mut pv, &mut l, &mut fb)?;
        spectra.flush().map_err(ioerr)?;
        let checkpoint_bytes = self.checkpoint_text(s)?.len();
        guard_output_bytes_with_limit(
            out,
            (pv.len() + 2 * checkpoint_bytes) as u64,
            self.config.scientific_output_budget_bytes()?,
        )?;
        spectra.write_all(&pv).map_err(ioerr)?;
        *last = Some(time);
        Ok(true)
    }
}
fn open_output(
    path: &Path,
    resume: bool,
    header: &str,
) -> Result<BufWriter<fs::File>, ForwardError> {
    let exists = path.exists();
    let mut f = BufWriter::new(
        fs::OpenOptions::new()
            .create(true)
            .write(true)
            .append(resume)
            .truncate(!resume)
            .open(path)
            .map_err(ioerr)?,
    );
    if !resume || !exists {
        writeln!(f, "{header}").map_err(ioerr)?;
    }
    Ok(f)
}
/// Bound execution entry point. Actual science invocations are separately
/// admitted by the controller; unit tests do not run a cosmological history.
pub fn run(config_text: &str, out: &Path, case: &str, resume: bool) -> Result<(), ForwardError> {
    if case.is_empty() || case.contains(',') || case.contains('\n') || case.contains('\r') {
        return Err(err("AXBI_CASE_ID"));
    }
    let cfg = DriverConfig::read(config_text)?;
    let (driver, mut state) = Driver::new(cfg)?;
    if resume {
        if fs::read_to_string(out.join("config.cfg")).map_err(ioerr)? != config_text
            || fs::read_to_string(out.join("source_identity.txt")).map_err(ioerr)?
                != compiled_identity()
        {
            return Err(err("AXBI_RESUME_IDENTITY"));
        }
        if fs::read_to_string(out.join("case_id.txt")).map_err(ioerr)? != case {
            return Err(err("AXBI_RESUME_CASE"));
        }
        state = driver.read_checkpoint(&out.join("checkpoint.txt"))?;
        reconcile_outputs(out, driver.background.point_at_scale(state.a)?.time_s)?;
    } else {
        if out.exists() {
            return Err(err("AXBI_OUTPUT_EXISTS"));
        }
        fs::create_dir_all(out.join("raw")).map_err(ioerr)?;
        fs::create_dir(out.join("checkpoints")).map_err(ioerr)?;
        fs::write(out.join("config.cfg"), config_text).map_err(ioerr)?;
        fs::write(out.join("source_identity.txt"), compiled_identity()).map_err(ioerr)?;
        fs::write(out.join("case_id.txt"), case).map_err(ioerr)?;
        fs::write(out.join("initial_state_id.txt"), &driver.config.initial_state_id).map_err(ioerr)?;
        fs::write(out.join("transport_variant.txt"), format!("inactive_hi_split={}\npassive_scope={}\ncheckpoint_version={}\ntransport_threads={}\nparallel_scope=persistent_cell_prepare_and_opt_in_jacobian_columns\nparallel_jacobian_columns={}\n", driver.config.inactive_hi_split, if driver.config.reactive_hi{"reversible_support"}else{"q0_forward_monotonic_only"}, if driver.config.reactive_hi{"V7"}else if driver.config.hei_split{"V6"}else if driver.config.heii_split{"V5"}else{"V4"}, driver.config.transport_threads, driver.config.parallel_jacobian_columns)).map_err(ioerr)?;
        fs::write(out.join("c2j_variant.txt"),format!("continuous_birth={}\nnonmonotone_search={}\nflrw_two_ordinate={}\nactual_angular_cells={}\n",driver.config.continuous_birth,driver.config.nonmonotone_search,driver.config.flrw_two_ordinate,driver.source.angular_cells.len())).map_err(ioerr)?;
        fs::write(out.join("metadata.txt"),"clock=elapsed proper seconds since zbar20\nframe=non-tilted normal tetrad\nmethod=binary64 BE split step-doubling empirical\nspectrum=fixed reference-q two-moment transport; total N/U includes active and passive source photons; support columns are conservative active-support/passive-cell envelope union, not a recovered density or exact populated support; Gamma uses active photons only; radiation stress includes both pools; legacy boundary outflow remains zero\nsolid_angle_weight_sr=normalized current quadrature for locally isotropic source; do not multiply stocks again\nspectra_cadence=initial; configured accepted-step interval(default60); each30wallsecondcheckpoint; terminal; fullgrid noaveraging\nuncertainty=no covariance/posterior supplied\ntail_tau=UNKNOWN\nscientific_admission=NOT_ISSUED\n").map_err(ioerr)?;
    }
    let mut h=open_output(&out.join("history.csv"),resume,"case_id,q_ref,Sigma,time_s,a,zbar,b,H_per_s,s_per_s,x_HII,x_HeII,x_HeIII,nH_proper_cm3,ne_proper_cm3,temperature_K,Gamma_HI_per_s,Gamma_HeI_per_s,Gamma_HeII_per_s,photon_n_per_H,photon_u_eV_per_H,J0_photon_u_eV_per_H,J1_photon_u_eV_per_H,J2_photon_u_eV_per_H,x_HI,x_HeI")?;
    let mut a=open_output(&out.join("abundances.csv"),resume,"run_id,time_s,zbar,Tgas_K,background_Tref_K,species_id,A,Z,charge,nproper,element_fraction,Ybaryon,electron_xe,normalization_registry")?;
    let mut p=open_output(&out.join("spectra.csv"),resume,"case_id,q_ref,Sigma,time_s,a,zbar,energy_low_eV,energy_high_eV,mu_center,solid_angle_weight_sr,photon_n_per_H,photon_u_eV_per_H")?;
    let mut l = open_output(
        &out.join("ledgers.csv"),
        resume,
        "case_id,time_s,ledger_name,residual,tolerance,status",
    )?;
    let mut fb=open_output(&out.join("feedback.csv"),resume,"case_id,time_s,a,H_per_s,effective_radiation_DeltaP_J_m3,ionizing_DeltaP_J_m3,effective_radiation_signed_deltaepsilon_J_m3,extra_energy_J_m3,extra_energy_ratio,total_DeltaP_J_m3")?;
    let mut rejects = open_output(
        &out.join("raw/rejections.csv"),
        true,
        "attempt,a,dln_a,error",
    )?;
    let mut last_spectrum_time = if resume {
        driver.saved_spectrum_time(out)?
    } else {
        None
    };
    if !resume {
        driver.output_batch(
            &state, case, out, true, &mut h, &mut a, &mut p, &mut l, &mut fb,
        )?;
        last_spectrum_time = Some(driver.background.point_at_scale(state.a)?.time_s);
    }
    if !resume {
        for writer in [&mut h, &mut a, &mut p, &mut l, &mut fb, &mut rejects] {
            writer.flush().map_err(ioerr)?;
        }
        driver.save_checkpoint_budget(out, &out.join("checkpoint.txt"), &state)?;
    }
    if resume {
        driver.ensure_spectrum_snapshot(&state, case, out, &mut last_spectrum_time, &mut p)?;
    }
    let started = Instant::now();
    let prior_wall = state.wall_elapsed_s;
    let mut last_save = Instant::now();
    let end = 1.0 / (1.0 + driver.config.end_zbar);
    let outcome = (|| {
        while state.a < end {
            state.wall_elapsed_s = prior_wall + started.elapsed().as_secs_f64();
            if state.wall_elapsed_s >= driver.config.max_wall_s
                || state.accepted >= driver.config.max_steps
                || state.attempts >= driver.config.max_attempts
                || state.rhs_evaluations >= driver.config.max_rhs
            {
                return Err(err("AXBI_RUNTIME_CAP"));
            }
            let previous = state.clone();
            let accepted = match driver.adaptive_step(&mut state) {
                Ok(value) => value,
                Err(e) => {
                    writeln!(
                        rejects,
                        "{},{},{},{e:?}",
                        state.attempts, state.a, state.next_dln_a
                    )
                    .map_err(ioerr)?;
                    rejects.flush().map_err(ioerr)?;
                    if state.consecutive_rejects >= 30
                        || state.next_dln_a < 1e-10
                        || state.rhs_evaluations >= driver.config.max_rhs
                    {
                        return Err(e);
                    }
                    false
                }
            };
            if !accepted {
                writeln!(
                    rejects,
                    "{},{},{},local_metric={}",
                    state.attempts, state.a, state.next_dln_a, state.last_error
                )
                .map_err(ioerr)?;
                if state.consecutive_rejects >= 30 || state.next_dln_a < 1e-10 {
                    return Err(err("AXBI_REJECT_CAP"));
                }
                continue;
            }
            let checkpoint_due = driver.spectrum_due(
                state.accepted,
                last_save.elapsed().as_secs_f64(),
                state.a == end,
            );
            if let Err(error) = driver.output_batch(
                &state,
                case,
                out,
                checkpoint_due,
                &mut h,
                &mut a,
                &mut p,
                &mut l,
                &mut fb,
            ) {
                let failed = state.clone();
                state = previous;
                state.attempts = failed.attempts;
                state.comparisons = failed.comparisons;
                state.rhs_evaluations = failed.rhs_evaluations;
                state.rejects = failed.rejects;
                state.wall_elapsed_s = failed.wall_elapsed_s;
                return Err(error);
            }
            if checkpoint_due {
                last_spectrum_time = Some(driver.background.point_at_scale(state.a)?.time_s);
                for writer in [&mut h, &mut a, &mut p, &mut l, &mut fb, &mut rejects] {
                    writer.flush().map_err(ioerr)?;
                }
                state.wall_elapsed_s = prior_wall + started.elapsed().as_secs_f64();
                driver.save_checkpoint_budget(
                    out,
                    &out.join(format!("checkpoints/{:08}.txt", state.accepted)),
                    &state,
                )?;
                driver.save_checkpoint_budget(out, &out.join("checkpoint.txt"), &state)?;
                check_resources(out, driver.config.output_budget_mib as u64 * 1024 * 1024)?;
                last_save = Instant::now();
            }
        }
        Ok(())
    })();
    state.wall_elapsed_s = prior_wall + started.elapsed().as_secs_f64();
    for writer in [&mut h, &mut a, &mut p, &mut l, &mut fb, &mut rejects] {
        writer.flush().map_err(ioerr)?;
    }
    driver.ensure_spectrum_snapshot(&state, case, out, &mut last_spectrum_time, &mut p)?;
    p.flush().map_err(ioerr)?;
    driver.save_checkpoint_budget(out, &out.join("checkpoint.txt"), &state)?;
    summarize_feedback(out)?;
    fs::write(out.join("RETURN.txt"),format!("status={}\na={}\naccepted={}\nattempts={}\nrejections={}\nrhs_evaluations={}\nwall_s={}\nmax_newton_residual={}\nlast_error={}\nresult={outcome:?}\nscientific_admission=NOT_ISSUED\n",if outcome.is_ok(){"COMPLETE_REPRESENTED_INTERVAL"}else{"STOPPED_CHECKPOINTED"},state.a,state.accepted,state.attempts,state.rejects,state.rhs_evaluations,state.wall_elapsed_s,state.max_newton_residual,state.last_error)).map_err(ioerr)?;
    outcome
}
fn check_resources(out: &Path, total_output_bytes: u64) -> Result<(), ForwardError> {
    let mut bytes = 0_u64;
    for e in fs::read_dir(out).map_err(ioerr)? {
        let e = e.map_err(ioerr)?;
        if e.path().is_file() {
            bytes += e.metadata().map_err(ioerr)?.len();
        }
    }
    if bytes > total_output_bytes {
        return Err(err("AXBI_OUTPUT_CAP"));
    }
    if let Ok(status) = fs::read_to_string("/proc/self/status") {
        if let Some(line) = status.lines().find(|s| s.starts_with("VmHWM:")) {
            if line
                .split_whitespace()
                .nth(1)
                .and_then(|s| s.parse::<u64>().ok())
                .unwrap_or(0)
                > 2 * 1024 * 1024
            {
                return Err(err("AXBI_RSS_CAP"));
            }
        }
    }
    Ok(())
}
/// Restore tables to the durable checkpoint; preserve discarded rows as raw
/// crash-tail evidence. Never append later rows to an earlier resumed state.
fn reconcile_outputs(out: &Path, time: f64) -> Result<(), ForwardError> {
    for (name, time_col) in [
        ("history.csv", 3),
        ("spectra.csv", 3),
        ("abundances.csv", 1),
        ("ledgers.csv", 1),
        ("feedback.csv", 1),
    ] {
        let file = out.join(name);
        let text = fs::read_to_string(&file).map_err(ioerr)?;
        let mut kept = String::new();
        let mut tail = String::new();
        for (i, line) in text.lines().enumerate() {
            let t = if i == 0 {
                0.0
            } else {
                line.split(',')
                    .nth(time_col)
                    .and_then(|s| s.parse::<f64>().ok())
                    .ok_or(err("AXBI_RESUME_TABLE"))?
            };
            if i == 0 || t <= time {
                kept.push_str(line);
                kept.push('\n');
            } else {
                tail.push_str(line);
                tail.push('\n');
            }
        }
        if !tail.is_empty() {
            let epoch = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_err(|_| err("AXBI_SYSTEM_CLOCK"))?
                .as_nanos();
            fs::write(out.join(format!("raw/crash_tail_{epoch}_{name}")), tail).map_err(ioerr)?;
            fs::write(file, kept).map_err(ioerr)?;
        }
    }
    Ok(())
}
fn summarize_feedback(out: &Path) -> Result<(), ForwardError> {
    let text = fs::read_to_string(out.join("feedback.csv")).map_err(ioerr)?;
    let coupling = 8.0 * std::f64::consts::PI * 6.67430e-11 / (3.0 * 299792458.0_f64.powi(2));
    let mut prev = None;
    let mut integral = 0.0;
    let mut max_ds = 0.0_f64;
    let mut max_energy = 0.0_f64;
    for line in text.lines().skip(1) {
        let cols = line.split(',').collect::<Vec<_>>();
        if cols.len() != 10 {
            return Err(err("AXBI_FEEDBACK_TABLE"));
        }
        let get = |i: usize| {
            cols[i]
                .parse::<f64>()
                .map_err(|_| err("AXBI_FEEDBACK_TABLE"))
        };
        let t = get(1)?;
        let a = get(2)?;
        let h = get(3)?;
        let stress = get(9)?;
        max_energy = max_energy.max(get(8)?);
        if let Some((pt, pa, ps)) = prev {
            integral += 0.5 * coupling * (a.powi(3) * stress + pa * ps) * (t - pt);
        }
        max_ds = max_ds.max((integral / a.powi(3) / h).abs());
        prev = Some((t, a.powi(3), stress));
    }
    fs::write(out.join("feedback_summary.txt"),format!("max_abs_delta_s_over_H={max_ds}\nmax_extra_energy_ratio={max_energy}\nthreshold=0.0001\nstatus={}\nkind=sampled_trapezoidal_perturbative_estimate_not_rigorous_bound\n",if max_ds<=1e-4&&max_energy<=1e-4{"WITHIN_DECLARED_DIAGNOSTIC_CEILING"}else{"EXCEEDS_DECLARED_DIAGNOSTIC_CEILING"})).map_err(ioerr)
}
