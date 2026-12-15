use std::sync::Arc;

use ndarray::{ Array1};

use crate::{residual::Residual, state::{State, density_solver::{DensityInitialization, Phase}, eos::{EosError, EosResult}}};


impl <R:Residual> State<R> {

    pub fn tpd(&self, other: &State<R>) -> f64{
        
        let hy = self.lnphi() + self.x.ln();
        let lnx= other.x.clone().ln();
        let hx = other.lnphi() + &lnx;

        (lnx.exp()*(hx-hy)).sum()
    }

    pub fn min_tpd(
        &self,
        xphase:DensityInitialization,
        x:Array1<f64>,
        tol:Option<f64>,
        it_max:Option<i32>) -> EosResult<MinTPD<R>>{

        let tol = tol.unwrap_or(1e-10);
        let max= it_max.unwrap_or(200);

        let ln_phiy = self.lnphi();
        let z = &self.x;
        let hy = Array1::from_shape_fn(z.len(), |i| ln_phiy[i] + z[i].ln() );

        // let guess = State::new_tpx(Arc::clone(&self.eos), self.t, self.p, x.clone(), Some(xphase))?;
       
        let mut x = x;
        // let mut dens = guess.d;

        for it in 0..max {

            // println!("TPD min iteration: {:}, dens: {:}, x: {:}, sumx: {:?}", it, dens, x, x.sum());
            // if self.min_tpd_step(&mut dens, &mut x, &hy, tol,)? {
            if self.min_tpd_step(&mut x, &hy, tol, xphase)? {
                
                break;
            } 

            if it == max - 1 {

                return Err(EosError::NotConverged("TPD min".to_string()))
            }
        }

        // let x_phase = State::new_trx(Arc::clone(&self.eos), self.t, dens, x.clone());
        // let x_phase = State::new_trx(Arc::clone(&self.eos), self.t, dens, x.clone());
        let x_phase = State::new_tpx(Arc::clone(&self.eos), self.t, self.p, x.clone(), Some(xphase))?;
        let ln_phix = x_phase.lnphi(); 
        let mut dg = 0.0;

        for i in 0..x.len() {
            
            let hx = ln_phix[i] + x[i].ln();
            dg += x[i] * (hx - hy[i])
        }
        let xphase: Phase = xphase.into();
        Ok(MinTPD::new(dg, x_phase, xphase))

    }
    
    fn min_tpd_step(
        &self,
        // dens: &mut f64,
        x:    &mut Array1<f64>, 
        hy:   &Array1<f64>, 
        tol:  f64,
        xphase: DensityInitialization
        )->Result<bool, EosError> {

            let n = x.len();
            // println!("guess rho: {}", dens);

            let s = State::new_tpx(Arc::clone(&self.eos), self.t, self.p, x.clone(), Some(xphase) )?;
            // let s = State::new_tpx(Arc::clone(&self.eos), self.t, self.p, x.clone(), Some(DensityInitialization::Guess(*dens)) )?;

            // println!("State_trial: {:}", s);
            // *dens = s.d;
            let ln_phi = s.lnphi();
            let ww = Array1::from_shape_fn(n, |i| (hy[i] - ln_phi[i]).exp());
            
            let sum = ww.sum();

            let mut err = 0.0;

            x.iter_mut().zip(&ww).for_each(|(x,&w)| {

                let new = w / sum;
                err += (*x - new).powi(2);
                *x = new;
            });
            
            Ok( err.sqrt() < tol)

    }
}



pub struct MinTPD<R:Residual> {
    pub dg: f64,
    pub state: Arc<State<R>>,
    pub phase: Phase,
}

impl<R:Residual> MinTPD<R> {

    pub fn new(dg:f64, state:State<R>, phase: Phase) -> Self{
        MinTPD{
            dg,
            state: Arc::new(state),
            phase,
        }
    }
}

impl<R:Residual> Into<(f64,Arc<State<R>>)> for MinTPD<R> {
    fn into(self) -> (f64,Arc<State<R>>) {
        (self.dg, self.state    )
    }
}

#[cfg(test)]
pub mod tests{
    use std::sync::Arc;

    use approx::assert_relative_eq;
    use ndarray::{array, Array1};
    use crate::{phase_equilibrium::PhaseEquilibrium, state::E};
    // use crate::{ models::{cpa::{SCPA, parameters::readyto::{acetic1a, water4c, water4c_acetic1a}}, cubic::models::SRK}, phase_equilibrium::PhaseEquilibrium, state::{E, State, density_solver::DensityInitialization::{Liquid, Vapor}}};
    
    use crate::state::{State, density_solver::DensityInitialization::{Liquid, Vapor}};

    #[cfg(feature = "cpa")]
    fn water_acetic_acid() -> E<crate::models::cpa::CPA>{
        
        use crate::models::cpa::tests::recipes;

        let w = recipes::water4c();
        let a = recipes::acetic1a();
        let b = recipes::water4c_acetic1a();

        let cpa = recipes::scpa(vec![w, a], vec![b]).unwrap();
        E::from(cpa)
    }

    #[cfg(feature = "cpa")]
    #[test]
    fn verify_tpd_close_to_bbpoint(){

        let t=313.15;
        let x=Array1::from_vec(vec![0.5,0.5]);

        let eos = water_acetic_acid();
        let eos = Arc::new(eos);

        let (p0, y0) = (1e5, array![0.5, 0.5]);
        let (pb, _) = PhaseEquilibrium::bbpy(eos.clone(), t, x.clone(), p0, y0, None, None).unwrap();

        let zphase = State::new_tpx(eos.clone(), t, pb, x.clone(), Some(Liquid)).unwrap();
        let (dg_zero, _) = zphase.min_tpd(Vapor, array![0.5,0.5], None, None).unwrap().into();

        assert_relative_eq!(dg_zero, 0.0, epsilon = 1e-10);

        let zphase = State::new_tpx(eos.clone(), t, pb * 1.2, x.clone(), Some(Liquid)).unwrap();
        let (dg, _) = zphase.min_tpd(Vapor, array![0.5,0.5], None, None).unwrap().into();
        
        assert!( dg > 0.0);
       
        let zphase = State::new_tpx(eos.clone(), t, pb * 0.8, x.clone(), Some(Liquid)).unwrap();
        let (dg, _) = zphase.min_tpd(Vapor, array![0.5,0.5], None, None).unwrap().into();
       
        assert!( dg < 0.0);


    }

}

#[cfg(test)]
pub mod debug{
    use std::sync::Arc;

    use approx::assert_relative_eq;
    use ndarray::{array, Array1};
    use crate::{phase_equilibrium::PhaseEquilibrium, state::E};
    // use crate::{ models::{cpa::{SCPA, parameters::readyto::{acetic1a, water4c, water4c_acetic1a}}, cubic::models::SRK}, phase_equilibrium::PhaseEquilibrium, state::{E, State, density_solver::DensityInitialization::{Liquid, Vapor}}};
    
    use crate::state::{State, density_solver::DensityInitialization::{Liquid, Vapor}};

    // use crate::models::cubic::tests::recipes;
    // #[test]
    // #[cfg(feature = "cubic")]
    // fn oil_scaling(){

    //     let model = crate::models::cubic::tests::recipes::oil_iuri();
    //     let eos = E::from(model);
    //     let eos = Arc::new(eos);
    //     let t = 500.;
    //     let p = 100e5;
    //     let z = array![1.96039992e-04, 6.86139973e-02, 4.90099980e-02, 9.80199961e-02, 1.47029994e-01, 4.90099980e-01, 1.47029994e-01];

    //     let zphase = State::new_tpx(Arc::clone(&eos), t, p, z.clone(), Some(Liquid)).unwrap();
    //     // println!("zphase: {:}", zphase); ok

    //     let trial_liq = array![1.42836738e-04, 1.42836738e-01, 1.42836738e-01, 1.42836738e-01, 1.42836738e-01, 2.85673475e-01, 1.42836738e-01];
    //     // let foo = State::new_tpx(Arc::clone(&eos), t, p, trial_liq.clone(), Some(Liquid)).unwrap();
    //     // println!("foo: {:}", foo); //ok

    //     let (dg_l, state_l) = zphase.min_tpd(Liquid, trial_liq, Some(1e-9), Some(100)).unwrap().into();

    //     println!("dg_l: {:}, state_l: {:}", dg_l, state_l); //ok

    // }
    // let model = oil_iuri();
}