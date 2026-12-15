use std::{f64::consts::SQRT_2,};


use crate::models::{R_GAS};


pub const SRK_KAPPA_FACTORS:  [f64; 3] = [0.480000, 1.57400, -0.17600];
pub const PR76_KAPPA_FACTORS: [f64; 3] = [0.374640, 1.54226, -0.26992];
pub const PR78_KAPPA_FACTORS: [f64; 4] = [0.374642, 1.48503, -0.164423, 0.016666];
use enum_dispatch::enum_dispatch;
use serde::{Deserialize, Serialize};
use strum::{AsRefStr, EnumString, VariantNames};

#[enum_dispatch(CubicModel)]
pub trait CubicModelTrait{

    // fn model() -> Self where Self: Sized;
    
    fn eps(&self)->f64;
    
    fn sig(&self)->f64;
    
    fn omega(&self,)->f64;
    
    fn psi(&self)->f64;
    
    fn kappa_from_w(&self,w:f64)->f64;

    fn acrit(&self,tc:f64,pc:f64)->f64{
    
        self.psi() * (R_GAS * tc).powf(2.0) / pc
    
    }
    fn bcrit(&self, tc:f64, pc:f64)->f64{

        self.omega() * R_GAS * tc / pc
    
    }

    fn to_string(&self)-> String;
}
#[derive(Clone,Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SRK;
#[derive(Clone,Debug, Default, PartialEq, Serialize, Deserialize)]

pub struct PR76;
#[derive(Clone,Debug, Default, PartialEq, Serialize, Deserialize)]

pub struct PR78;

impl CubicModelTrait for SRK{

    fn omega(&self,)->f64 {
        0.08664
    }
    fn psi(&self)->f64 {
        0.42748
    }
    fn eps(&self)->f64 {
        0.0
    }
    fn sig(&self)->f64 {
        1.0
    }
    fn to_string(&self)-> String {
        "SRK".to_string()
    }

    fn kappa_from_w(&self,w:f64)->f64 {
        let factors = &SRK_KAPPA_FACTORS;
        factors[0] + w*factors[1] + w.powi(2)*factors[2]

    }

}

impl CubicModelTrait for PR76 {
    
    fn omega(&self,)->f64 {
        // 0.07780
        0.07779607390388846
    }
    fn psi(&self)->f64 {
        // 0.45724
        0.4572355289213822
    }
    fn eps(&self)->f64 {
        1.0 - SQRT_2
    }

    fn sig(&self)->f64 {
        1.0 + SQRT_2
    }

    fn to_string(&self)-> String {
        "PR76".to_string()    
    }

    fn kappa_from_w(&self,w:f64)->f64 {
        let factors = &PR76_KAPPA_FACTORS;
        factors[0] + w*factors[1] + w.powi(2)*factors[2]

    }
}

impl CubicModelTrait for PR78 {
    
    fn omega(&self,)->f64 {
        PR76.omega()
    }
    fn psi(&self)->f64 {
        PR76.psi()
    }
    fn eps(&self)->f64 {
        PR76.eps()
    }

    fn sig(&self)->f64 {
        PR76.sig()
    }

    fn to_string(&self)-> String {
        "PR78".to_string()    
    }

    fn kappa_from_w(&self,w:f64)->f64 {

        let factors76 = &PR76_KAPPA_FACTORS;
        let factors78 = &PR78_KAPPA_FACTORS;

        if w < 0.491 {
            factors76[0] + w*factors76[1] + w.powi(2) * factors76[2]

        } else{
            factors78[0] + w*factors78[1] + w.powi(2) * factors78[2] + w.powi(3) * factors78[3]
        }
        
    }
}

#[enum_dispatch]
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, EnumString, AsRefStr, VariantNames)]
#[strum(serialize_all = "lowercase", ascii_case_insensitive)]
#[serde(try_from = "String", into = "String")]
pub enum CubicModel {
    SRK,
    PR76,
    PR78,
}
impl CubicModel {
    pub const OPTIONS: [&'static str; Self::VARIANTS.len()] =
        *Self::VARIANTS.first_chunk().unwrap();
}

impl TryFrom<String> for CubicModel {
    type Error = String;

    fn try_from(value: String) -> Result<Self, Self::Error> {
        value
            .parse()
            .or_else(|_| value.to_lowercase().parse())
            .map_err(|_| {
                format!(
                    "Unknown cubic model: '{}'. Available options: [{}].",
                    value,
                    Self::OPTIONS.join(", ")
                )
            })
    }
}
impl From<CubicModel> for String {
    fn from(value: CubicModel) -> Self {
        value.as_ref().to_owned()
    }
}
// #[derive(Clone,Debug,Serialize,Deserialize,PartialEq)]
// #[serde(rename_all = "lowercase")]

// pub enum CubicModelTraitOption {
//     SRK,
//     PR76,
//     PR78
// }


// impl From<CubicModelTraitOption> for CubicModel {
    
//     fn from(value: CubicModelTraitOption) -> Self {
        
//         match value {

//             CubicModelTraitOption::SRK => SRK.into(),
//             CubicModelTraitOption::PR76 => PR76.into(),
//             CubicModelTraitOption::PR78 => PR78.into(),


//         }    
//     }
// }



#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn assert_model_parse() {
        for name in [r#""srk""#, r#""SrK""#, r#""SRK""#] {
            let srk: CubicModel = serde_json::from_str(name).unwrap();
            assert_eq!(srk, CubicModel::SRK(SRK));
        }

        let pr76: CubicModel =
            serde_json::from_str(r#""pr76""#).unwrap();

        let pr78: CubicModel =
            serde_json::from_str(r#""pr78""#).unwrap();

        assert_eq!(pr76, CubicModel::PR76(PR76));
        assert_eq!(pr78, CubicModel::PR78(PR78));
    }

    #[test]
    fn assert_model_serialize() {
        let models = [
            (CubicModel::SRK(SRK), r#""srk""#),
            (CubicModel::PR76(PR76), r#""pr76""#),
            (CubicModel::PR78(PR78), r#""pr78""#),
        ];

        for (model, expected) in models {
            assert_eq!(
                serde_json::to_string(&model).unwrap(),
                expected
            );
        }
    }

    #[test]
    fn assert_invalid_model() {
        let err = serde_json::from_str::<CubicModel>(r#""unknown""#).unwrap_err();
        assert!(err.to_string().contains(
            "Unknown cubic model: 'unknown'. Available options: [srk, pr76, pr78]."
        ));
    }
}
