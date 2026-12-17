use ndarray::Array2;

use crate::models::cubic::models::{CubicModel,CubicModelTrait};

use super::alpha::Alpha;
use super::mixing_rule::{MixingRule,MixingRuleModel};
use super::combining_rule::{CombiningRule,CombiningRuleModel};

use super::binary::{Kij, CubicBinaryRecord};
use super::config::CubicConfig;

pub use super::pure::{CubicPureRecord, PureParameters};

#[derive(Clone,Debug)]
pub struct CubicParameters {

    pub config    : CubicConfig,
    pub model     : CubicModel,
    pub tc        : Vec<f64>,
    pub pc        : Vec<f64>,
    pub alpha     : Alpha,
    pub combr     : CombiningRule,
    pub mix       : MixingRule,
    pub kij       : Array2<Kij>,
    pub aij       : Array2<f64>,
    pub bij       : Array2<f64>,
    pub cij       : Array2<f64>,
    pub properties: crate::parameters::Properties,

}



impl crate::parameters::Parameters for CubicParameters {
    type Pure = CubicPureRecord;
    type Binary = CubicBinaryRecord;
    type Config = CubicConfig;

    fn from_raw(
        pure:Vec<Self::Pure>, 
        binary: crate::parameters::BinaryMap<Self::Binary>, 
        properties: crate::parameters::Properties, 
        config: Self::Config) -> Result<Self, Box<dyn std::error::Error>> {

        let n = pure.len();
        
        let model: CubicModel = config.model.clone().into();
        let combr: CombiningRule = config.combining_rule.clone().into();
        let mix = config.mixing_rule.clone().into();
        

        let [mut a_, mut b_] = [Vec::with_capacity(n), Vec::with_capacity(n)];

        let mut c             = Vec::with_capacity(n);
        let mut tc            = Vec::with_capacity(n);
        let mut pc_           = Vec::with_capacity(n);
        let mut alpha_records = Vec::with_capacity(n);
        // let mut binary_ = Array2::default((n,n));
        let mut kij = Array2::default((n,n));

        for r in pure.into_iter(){
            
            match r.parameters {

                PureParameters::Classic { pc } => {
                    pc_.push(pc);
                    a_.push(model.acrit(r.tc, pc));
                    b_.push(model.bcrit(r.tc, pc));
                    // (tc, pc, vc) -> c
                }
                PureParameters::Regressed { a, b } => {
                    pc_.push(f64::NAN);
                    a_.push(a);
                    b_.push(b);

                }
            }

            c.push(r.c.unwrap_or_default());
            tc.push(r.tc);
            alpha_records.push(r.alpha);

        }

        binary.into_iter().for_each(|((i,j),b)| {

            kij[(i,j)] = b.kij.clone();
            kij[(j,i)] = b.kij;

        });

        let alpha = config.alpha.build(&properties.names, alpha_records, &model)?;
        let [aij, bij, cij] = combr.apply(a_, b_, c);
        // let options = CubicConfig::new(model, alpha, combr, mix);
        Ok(
        Self{
            aij,
            bij,
            cij,
            tc,
            pc:pc_,
            model,
            mix,
            combr,
            alpha,
            kij,
            config,
            properties,
            // binary_records
        })


    }

    fn properties(&self)->&crate::parameters::Properties {
        &self.properties
    }
}




impl std::fmt::Display for CubicParameters {

    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        
        
        if self.tc.len() == 1 {
            write!(f, "CubicParameters(\n\tmodel={:?},\n\ta={:?},\n\tb={:?},\n\tc={:?},\n\ttc={:?},\n\t{})",
                self.model.to_string(),
                self.aij[(0,0)],
                self.bij[(0,0)],
                self.cij[(0,0)],
                self.tc[0],
                self.alpha.to_string(),
            )

        } else {

            let mut ab = vec![];

            for mat in [&self.aij, &self.bij] {
                let s = mat
                .rows()
                .into_iter()
                .map(|row| row.to_string())
                .collect::<Vec<_>>()
                .join(",\n\t    ");
                ab.push(s);
            }

            let mut kij = vec![];

            for mat in [&self.kij] {
                let s = mat
                .rows()
                .into_iter()
                .map(|row| row.to_string())
                .collect::<Vec<_>>()
                .join(",\n\t    ");
                kij.push(s);

            }
            // let sbin = self.kij
            // .rows()
            // .into_iter()
            // .map(|row| row.to_string())
            // .collect::<Vec<_>>()
            // .join("\n\t       ");
            // let saij = self.aij
            // .rows()
            // .into_iter()
            // .map(|row| row.to_string())
            // .collect::<Vec<_>>()
            // .join("\n\t       ");
            // let sbij = self.bij
            // .rows()
            // .into_iter()
            // .map(|row| row.to_string())
            // .collect::<Vec<_>>()
            // .join("\n\t       ");

            write!(f, "CubicParameters(\n\tconfig={:?},\n\ttc={:?},\n\t{},\n\taij=[{}],\n\tbij=[{}],\n\tkij=[{}]\n)",
                serde_json::to_string(&self.config),
                self.tc,
                self.alpha.to_string(),
                ab[0],
                ab[1],
                kij[0]
            )

        }

    }
}
