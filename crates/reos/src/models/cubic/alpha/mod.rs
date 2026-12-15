use enum_dispatch::enum_dispatch;
use serde::{Deserialize, Serialize};
use thiserror::Error;

use paste::paste;

pub mod twu91;
pub mod soave;
// pub mod twu91;

use soave::Soave;
use twu91::Twu91;

use crate::models::cubic::{models::CubicModels,};

pub trait AlphaModel: Sized {

    fn build<A: AsRef<str>>(
        names: &[A],
        records: Vec<AlphaRecord>,
        model: &CubicModels,
    ) -> Result<Self, AlphaError>;

    fn alpha(&self, t: f64, tc: &[f64]) -> Vec<f64>;

    fn dalpha_dt(&self, t: f64, tc: &[f64]) -> Vec<f64>;
}


#[derive(Serialize, Deserialize, Clone, Debug)]
#[serde(rename_all = "snake_case")]
#[serde(tag = "type")] //nice
// #[serde(untagged)]
pub enum AlphaRecord {
    Soave{w:f64},
    SoaveCpa{c1:f64},
    // SoaveCpa{c1:f64},
    Twu91{l:f64, m:f64, n:f64},
    // Twu91AcentricFactor{l:f64, m:f64, n:f64} 
}

impl std::fmt::Display for AlphaRecord {

    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        
        match self {
            
            Self::Soave { w } => write!(f, "w={w}"),
            Self::SoaveCpa { c1 } => write!(f, "c1={c1}"),
            Self::Twu91 { l, m, n } => write!(f, "L={l}, M={m}, N={n}")
            // Self::Twu91AcentricFactor { l, m, n } => write!(f, "L={l}, M={m}, N={n}")

        }
    }

}
#[derive(Error, Debug, PartialEq)]
pub enum AlphaError {
    #[error("Components [{0}] alpha parameters didnt match the choosen Alpha Model")]
    AssociatedRecord(String)
}


macro_rules! impl_alpha {
    ($($var:ident),* $(,)?) => {

        #[derive(Debug, Clone, PartialEq)]
        pub enum Alpha {
            $($var($var),)*
        }

        #[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
        #[serde(rename_all = "lowercase")]
        pub enum AlphaOption {
            $($var,)*
        }

        impl AlphaOption {

            pub fn build<A: AsRef<str>>(
                self,
                names: &[A],
                records: Vec<AlphaRecord>,
                model: &CubicModels,
            ) -> Result<Alpha, AlphaError> {

                match self {
                    $(
                        Self::$var => $var::build(
                            names, records, model
                        ).map(|inner| Alpha::$var(inner)),
                    )*
                }
            }
        }

        impl Alpha {

            pub fn alpha(&self, t: f64, tc: &[f64]) -> Vec<f64> {
                match self {
                    $(
                        Self::$var(inner) => inner.alpha(t, tc),
                    )*
                }
            }

            pub fn dalpha_dt(&self, t: f64, tc: &[f64]) -> Vec<f64> {
                match self {
                    $(
                        Self::$var(inner) => inner.dalpha_dt(t, tc),
                    )*
                }
            }
        }


        impl std::fmt::Display for Alpha {

            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {

                match self {
                    $(Self::$var(inner) => std::fmt::Display::fmt(inner, f),)*
                }
            }
        }
    };
}

impl_alpha!(Soave, Twu91);

impl Default for AlphaOption {
    fn default() -> Self {
        Self::Soave
    }
}

// #[derive(Debug)]
// pub enum AlphaParameters<'a> {
//     Soave(&'a [f64]),
//     Twu91(&'a [[f64; 3]]),
// }
// impl AlphaParameters<'_> {

//     pub fn soave(self) -> Option<Vec<f64>> {
//         match self {
//             Self::Soave(values) => Some(values.into()),
//             _ => None,
//         }
//     }

//     pub fn twu91(self) -> Option<Vec<[f64; 3]>> {
//         match self {
//             Self::Twu91(values) => Some(values.into()),
//             _ => None,
//         }
//     }
// }
// impl
// #[derive(Clone,Debug,Serialize,Deserialize,PartialEq)]
// #[serde(rename_all = "lowercase")]
// pub enum AlphaOption {
//     Soave,
//     Twu91
// }

// impl Default for AlphaOption {

//     fn default() -> Self {
//         Self::Soave
//     }
// }
// impl From<AlphaOption> for Alpha {
    
//     fn from(value: AlphaOption) -> Self {
//         match value {

//             AlphaOption::Soave => Self::soave(),
//             AlphaOption::Twu91 => Self::twu91(),

//         }    
//     }
// }



#[cfg(test)]
mod tests {

    use super::*;

    use crate::models::cubic::{
        alpha::AlphaOption,
        models::PR78,
    };

    
    // #[test]
    // fn from_cpa_record() {

    //     let model: CubicModels = PR78.into();
    //     let c1 = 0.67359;

    //     let alpha = AlphaOption::Soave.build(
    //         &["foo"],
    //         vec![AlphaRecord::SoaveCpa { c1 }],
    //         &model,
    //     ).unwrap();

    //     assert_eq!(
    //         alpha.to_string(),
    //         "kappa=[0.67359],\nw=[]"
    //     );
    // }



    #[test]
    fn invalid_record() {

        let model: CubicModels = PR78.into();

        let result = AlphaOption::Soave.build(
            &["foo", "bar"],
            vec![
                AlphaRecord::Soave { w: 0.275 },
                AlphaRecord::Twu91 {
                    l: 0.1,
                    m: 0.9,
                    n: 2.0,
                },
            ],
            &model,
        );

        assert_eq!(
            result.unwrap_err(),
            AlphaError::AssociatedRecord("bar".to_string())
        );
    }
}