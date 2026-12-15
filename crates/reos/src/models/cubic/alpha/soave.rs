use serde::{Deserialize, Serialize};

use crate::models::cubic::{alpha::{AlphaError, AlphaModel, AlphaRecord, Alpha}, models::{CubicModelTrait, CubicModel}, parameters};


#[derive(Clone,Debug, PartialEq)]
pub struct Soave{
    pub kappa: Vec<f64>,
    pub acentric_factor: Vec<f64>,
}
// pub struct Soave(pub Vec<f64>);

impl AlphaModel for Soave {

    // fn parameters(&self) -> super::AlphaParameters<'_> {
    //     // self.0.into()
    //     super::AlphaParameters::Soave(&self.0)
    // }
    fn build<A: AsRef<str>>(names:&[A], records:Vec<AlphaRecord>, model: &CubicModel) -> Result<Self, AlphaError> {
        // let mut errors = vec![];
        let mut errors = vec![];
        let mut kappa = Vec::with_capacity(records.len());
        let mut acentric_factor = Vec::with_capacity(records.len());
        records.into_iter().enumerate().for_each(|(i, r)| {
            
             if let AlphaRecord::Soave { w } = r {

                acentric_factor.push(w);
                kappa.push(model.kappa_from_w(w))
            }

            else if let AlphaRecord::SoaveCpa { c1 } = r {

                kappa.push(c1)

            } else {
                errors.push(names[i].as_ref());

                // Err(AlphaError::AssociatedRecord(names[i].as_ref().to_string()))
            }
        });

        // .filter_map(|res| res.map_err(| e| errors.push(e)).ok() )
        // .collect();

        if errors.len() != 0 {

            let e = errors.join(",");
            Err(AlphaError::AssociatedRecord(e))
        
        } else {

            Ok(Soave{acentric_factor, kappa})
        }
    }

    fn alpha(&self,t:f64, tc:&[f64]) -> Vec<f64>{

        let kappa = &self.kappa;
        tc.iter().enumerate().map(|(i, tc)| {
            
            let tr = t / tc;
            (1.0 + kappa[i] * (1.0 - tr.sqrt())).powi(2)

        })
        .collect()
    }

    fn dalpha_dt(&self,t:f64,tc:&[f64]) -> Vec<f64> {
        
        let kappa = &self.kappa;
        let alpha = self.alpha(t, tc);

        tc.iter().enumerate().map(|(i, tc)| {
            
            let tr = t / tc;
            - kappa[i] * (alpha[i] * tr).sqrt() / t

        })
        .collect()
    }
    

}
impl std::fmt::Display for Soave {

    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {

        write!(f, "kappa={:?},\nw={:?}", self.kappa, self.acentric_factor)
    }
}

#[cfg(test)]
mod tests {
    use crate::models::cubic::{
        alpha::{AlphaOption, AlphaRecord},
        models::{CubicModelTrait, CubicModel, PR78},
    };

    #[test]
    fn from_record() {
        let names = ["foo"];
        let model: CubicModel = PR78.into();
        let w = 0.275;

        let alpha = AlphaOption::Soave
            .build(&names, vec![AlphaRecord::Soave { w }], &model)
            .unwrap();

        assert_eq!(
            alpha.to_string(),
            format!("kappa={:?},\nw=[0.275]", vec![model.kappa_from_w(w)])
        );
    }

    #[test]
    fn from_json() {
        let model: CubicModel = PR78.into();

        let json = r#"
            {
                "type": "soave",
                "w": 0.275
            }
        "#;
        let record: AlphaRecord = serde_json::from_str(json).unwrap();

        let alpha = AlphaOption::Soave
            .build(&["foo"], vec![record], &model)
            .unwrap();

        assert_eq!(
            alpha.to_string(),
            format!("kappa={:?},\nw=[0.275]", vec![model.kappa_from_w(0.275)])
        );
    }
}
