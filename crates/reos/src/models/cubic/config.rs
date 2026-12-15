use serde::{Deserialize, Serialize};


use crate::models::cubic::models::CubicModel;

pub use super::alpha::AlphaOption;
pub use super::combining_rule::CombiningRuleOption;
pub use super::mixing_rule::MixingRuleOption;

// #[derive(Clone, Debug)]
// pub struct CubicParamet{
//     pub model:CubicModel,
//     pub alpha:Alpha,
//     pub combr:CombiningRule,
//     pub mix:MixingRule,
// }

#[derive(Clone, Debug, Serialize, Deserialize,PartialEq)]
pub struct CubicOptions{
    #[serde(alias = "cubic_model")]
    pub model:CubicModel,
    #[serde(default, alias = "alpha_model")]
    pub alpha:AlphaOption,
    #[serde(default)]
    pub combining_rule:CombiningRuleOption,
    #[serde(default)]
    pub mixing_rule:MixingRuleOption,
    
}

// impl From<CubicOptions> for CubicOptions {

//     fn from(value: CubicOptions) -> Self {
        
//         CubicOptions { model: value.model.into(), alpha: value.alpha.into(), combr: value.combr.into(), mix: value.mix.into() }

//     }
    
// }
impl CubicOptions {

    pub fn new(model: CubicModel, alpha: AlphaOption,  combining_rule: CombiningRuleOption, mixing_rule:MixingRuleOption,) -> Self {

        Self { model, alpha, combining_rule, mixing_rule}
    }

    pub fn classic(model: CubicModel, alpha: AlphaOption) -> Self{

        Self { model, alpha, combining_rule: CombiningRuleOption::default(), mixing_rule: MixingRuleOption::default() }

    }

    pub fn classic_soave(model:CubicModel) -> Self {

        Self::classic(model, AlphaOption::Soave.into())
        // Self { model, alpha: Alpha::soave(), combr: CombiningRule::default(), mix: MixingRule::default() }
    }

}
