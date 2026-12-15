use enum_dispatch::enum_dispatch;
use serde::{Deserialize, Serialize};
use strum::{AsRefStr, EnumString, VariantNames};
use thiserror::Error;

use paste::paste;

pub mod twu91;
pub mod soave;
// pub mod twu91;

use soave::Soave;
use twu91::Twu91;

use crate::models::cubic::{models::CubicModel,};

pub trait AlphaModel: Sized {

    fn build<A: AsRef<str>>(
        names: &[A],
        records: Vec<AlphaRecord>,
        model: &CubicModel,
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

        #[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, EnumString, AsRefStr, VariantNames)]
        #[strum(serialize_all = "lowercase", ascii_case_insensitive)]
        #[serde(try_from = "String", into = "String")]
        pub enum AlphaOption {
            $($var,)*
        }

        impl AlphaOption {
            pub const OPTIONS: [&'static str; Self::VARIANTS.len()] =
                *Self::VARIANTS.first_chunk().unwrap();

            pub fn build<A: AsRef<str>>(
                self,
                names: &[A],
                records: Vec<AlphaRecord>,
                model: &CubicModel,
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

impl TryFrom<String> for AlphaOption {
    type Error = String;

    fn try_from(value: String) -> Result<Self, Self::Error> {
        value.parse().map_err(|_| {
            format!(
                "Unknown alpha model: '{}'. Available options: [{}].",
                value,
                Self::OPTIONS.join(", ")
            )
        })
    }
}

impl From<AlphaOption> for String {
    fn from(value: AlphaOption) -> Self {
        value.as_ref().to_owned()
    }
}

impl Default for AlphaOption {
    fn default() -> Self {
        Self::Soave
    }
}

#[cfg(test)]
mod tests {

    use super::*;

    use crate::models::cubic::{
        alpha::AlphaOption,
        models::PR78,
    };

    
    // #[test]
    // fn from_cpa_record() {

    //     let model: CubicModel = PR78.into();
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
    fn alpha_option_json() {
        let options = [
            (AlphaOption::Soave, r#""Soave""#, r#""soave""#),
            (AlphaOption::Twu91, r#""TWU91""#, r#""twu91""#),
        ];

        for (option, input, expected) in options {
            assert_eq!(serde_json::from_str::<AlphaOption>(input).unwrap(), option);
            assert_eq!(serde_json::to_string(&option).unwrap(), expected);
        }

        let err = serde_json::from_str::<AlphaOption>("\"unknown\"").unwrap_err();
        let expected = format!(
            "Unknown alpha model: 'unknown'. Available options: [{}].",
            AlphaOption::OPTIONS.join(", ")
        );
        assert!(err.to_string().contains(&expected), "{err}");
    }

    #[test]
    fn invalid_record() {

        let model: CubicModel = PR78.into();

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
