use serde::{Deserialize, Serialize};

use super::alpha::AlphaRecord;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CubicPureRecord {
    pub tc: f64,
    pub c: Option<f64>,
    #[serde(flatten)]
    pub parameters: PureParameters,
    // #[serde(flatten)]
    pub alpha: AlphaRecord,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(untagged)]
pub enum PureParameters {
    Classic {
        pc: f64,
    },

    Regressed {
        #[serde(alias = "a0")]
        a: f64,
        b: f64,
    },
}

impl std::fmt::Display for PureParameters {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Classic { pc } => write!(f, "{pc} Pa",),
            Self::Regressed { a, b } => write!(f, "a={a}, b={b}"),
        }
    }
}
impl CubicPureRecord {
    pub fn classic(tc: f64, pc: f64, alpha: AlphaRecord, c: Option<f64>) -> Self {
        let parameters = PureParameters::Classic { pc };
        Self {
            tc,
            parameters,
            c,
            alpha,
        }
    }
    pub fn regressed(a: f64, b: f64, tc: f64, alpha: AlphaRecord, c: Option<f64>) -> Self {
        let parameters = PureParameters::Regressed { a, b };
        Self {
            tc,
            parameters,
            c,
            alpha,
        }
    }

    pub fn classic_soave(tc: f64, pc: f64, w: f64, c: Option<f64>) -> Self {
        Self::classic(tc, pc, AlphaRecord::Soave { w }, c)
    }

    pub fn regressed_soave(a: f64, b: f64, tc: f64, c1: f64, c: Option<f64>) -> Self {
        Self::regressed(a, b, tc, AlphaRecord::SoaveCpa { c1 }, c)
    }
}

impl std::fmt::Display for CubicPureRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "CubicPureRecord(tc={} K, {}, {})",
            self.tc, self.parameters, self.alpha
        )
    }
}

#[cfg(test)]
mod tests {
    use approx::assert_relative_eq;

    use crate::parameters::PureRecord;

    use super::{AlphaRecord, CubicPureRecord, PureParameters};

    #[test]
    fn deserializes_classic_record() {
        let json = r#"{
            "molar_weight": 0.0,
            "name": "1,1-dimethoxyethane",
            "tc": 507.8,
            "c": -1.5928999999999998e-6,
            "pc": 3772999.9999999995,
            "alpha": {
                "type": "twu91",
                "l": 0.1447,
                "m": 0.8299,
                "n": 2.9049
            }
        }"#;
        let record: CubicPureRecord = serde_json::from_str(json).unwrap();

        assert_eq!(record.tc, 507.8);
        assert_eq!(record.c, Some(-1.5928999999999998e-6));
        let PureParameters::Classic { pc } = record.parameters else {
            panic!("expected classic parameters");
        };
        assert_relative_eq!(pc, 3772999.9999999995);
        assert!(matches!(
            record.alpha,
            AlphaRecord::Twu91 { l, m, n } if (l, m, n) == (0.1447, 0.8299, 2.9049)
        ));
    }

    #[test]
    fn deserializes_regressed_record_with_a0_alias() {
        let json = r#"{
            "tc": 647.14,
            "a0": 0.12277,
            "b": 0.0000145,
            "alpha": { "type": "soave_cpa", "c1": 0.6736 }
        }"#;
        let record: CubicPureRecord = serde_json::from_str(json).unwrap();

        assert_eq!(record.tc, 647.14);
        assert_eq!(record.c, None);
        assert!(matches!(
            record.parameters,
            PureParameters::Regressed { a, b } if (a, b) == (0.12277, 0.0000145)
        ));
        assert!(matches!(
            record.alpha,
            AlphaRecord::SoaveCpa { c1 } if c1 == 0.6736
        ));
    }

    #[test]
    fn to_json() {
        let cubic = CubicPureRecord::classic(
            507.87,
            37.73e5,
            AlphaRecord::Twu91 {
                l: 0.1447,
                m: 0.8299,
                n: 2.9049,
            },
            Some(-1.63e-6),
        );
        let record = PureRecord::new(0.0, "1,1-dimethoxyethane", cubic);
        let actual = serde_json::to_string(&record).unwrap();

        let expected = r#"{
            "molar_weight": 0.0,
            "name": "1,1-dimethoxyethane",
            "tc": 507.87,
            "c": -1.63e-6,
            "pc": 37.73e5,
            "alpha": {
                "type": "twu91",
                "l": 0.1447,
                "m": 0.8299,
                "n": 2.9049
            }
        }"#;

        assert_eq!(
            serde_json::from_str::<serde_json::Value>(&actual).unwrap(),
            serde_json::from_str::<serde_json::Value>(expected).unwrap(),
        );
    }
}
