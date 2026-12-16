use serde::{Deserialize, Serialize};


use crate::models::cubic::mixing_rule::MixingRule;
use crate::models::cubic::models::CubicModel;

pub use super::alpha::AlphaOption;
pub use super::combining_rule::CombiningRule;


#[derive(Clone, Debug, Serialize, Deserialize,PartialEq)]
pub struct CubicConfig{
    #[serde(alias = "cubic_model")]
    pub model:CubicModel,
    #[serde(default, alias = "alpha_model")]
    pub alpha:AlphaOption,
    #[serde(default)]
    pub combining_rule:CombiningRule,
    #[serde(default)]
    pub mixing_rule:MixingRule,
    
}

// impl From<CubicConfig> for CubicConfig {

//     fn from(value: CubicConfig) -> Self {
        
//         CubicConfig { model: value.model.into(), alpha: value.alpha.into(), combr: value.combr.into(), mix: value.mix.into() }

//     }
    
// }
impl CubicConfig {

    pub fn new(model: CubicModel, alpha: AlphaOption,  combining_rule: CombiningRule, mixing_rule:MixingRule,) -> Self {

        Self { model, alpha, combining_rule, mixing_rule}
    }

    pub fn classic(model: CubicModel, alpha: AlphaOption) -> Self{

        Self { model, alpha, combining_rule: CombiningRule::default(), mixing_rule: MixingRule::default() }

    }

    pub fn classic_soave(model:CubicModel) -> Self {

        Self::classic(model, AlphaOption::Soave.into())
        // Self { model, alpha: Alpha::soave(), combr: CombiningRule::default(), mix: MixingRule::default() }
    }

}
