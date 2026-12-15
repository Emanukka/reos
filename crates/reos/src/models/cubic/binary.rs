use serde::{Deserialize, Serialize};
#[derive(Clone,Serialize, Deserialize, Debug, PartialEq)]
#[serde(untagged)]

pub enum Kij {
    Cons(f64),
    Linear(f64, f64),
}

#[derive(Clone,Debug,Serialize, Deserialize)]
pub struct CubicBinaryRecord{
    pub kij: Kij,
}


impl std::fmt::Display for Kij {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Cons(a) => write!(f, "{}", a),
            Self::Linear(a, b) => write!(f, "({},{})", a, b),
        }
    }
}

impl std::fmt::Display for CubicBinaryRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "kij: {}", self.kij)
    }
}

impl Default for Kij {
    fn default() -> Self {
        Self::Cons(0.0)
    }
}

impl Default for CubicBinaryRecord {
    fn default() -> Self {
        Self { kij: Kij::default() }
    }
}

// derivatives

impl Kij {
    #[inline]
    pub fn value(&self, t: f64) -> f64 {
        match self {
            Self::Cons(a) => *a,
            Self::Linear(a, b) => a + b * t,
        }
    }

    #[inline]
    pub fn dt(&self, _t: f64) -> f64 {
        match self {
            Self::Cons(_) => 0.0,
            Self::Linear(_, b) => *b,
        }
    }


}
#[cfg(test)]
mod tests {

    use crate::models::cubic::binary::{CubicBinaryRecord, Kij};


    #[test]
    fn test1() {
        let kij = Kij::Linear(1., 2.);

        let s = r#"
        {
            "kij": [1.0, 2.0]
        }
        "#;

        assert_eq!(
            serde_json::from_str::<CubicBinaryRecord>(s).unwrap().kij,
            kij
        );
    }

    #[test]
    fn test2() {
        let kij = Kij::Cons(1.);

        let s = r#"
        {
            "kij": 1.0
        }
        "#;

        assert_eq!(
            serde_json::from_str::<CubicBinaryRecord>(s).unwrap().kij,
            kij
        );
    }
}