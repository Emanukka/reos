use serde::{Deserialize, Serialize};

use crate::models::cubic::{alpha::{AlphaError, AlphaModel, AlphaRecord, Alpha}, models::{ CubicModels}};

#[derive(Clone,Debug, PartialEq)]
pub struct Twu91(pub Vec<[f64;3]>);

impl AlphaModel for Twu91 {

    // fn parameters(&self) -> AlphaParameters<'_> {
    //     AlphaParameters::Twu91(&self.0)
    // }

    fn build<A: AsRef<str>>(names:&[A], records:Vec<AlphaRecord>, _: &CubicModels) -> Result<Self, AlphaError> {

        let mut errors = vec![];
        let mut lmn = Vec::with_capacity(records.len());
        
        records.into_iter().enumerate().for_each(|(i, r)| {
            
             if let AlphaRecord::Twu91 { l, m, n } = r {
                
                lmn.push([l, m, n])
                
            } else {

                // Err(AlphaError::AssociatedRecord(names[i].as_ref().to_string()))
                errors.push(names[i].as_ref());
            }
        });

        if errors.len() != 0 {

            Err(AlphaError::AssociatedRecord(errors.join(",")))
        
        } else {

            Ok(Twu91(lmn))

        }
    }
    fn alpha(&self,t:f64, tc:&[f64]) -> Vec<f64>{

        tc.iter().enumerate().map(|(i, tc)| {

            let tr = t / tc;
            let [l, m, n] = self.0[i];
            tr.powf(n * (m - 1.)) * (l * (1. - tr.powf(n * m))).exp()

        })
        .collect()
    }

    fn dalpha_dt(&self,t:f64,tc:&[f64]) -> Vec<f64> {

        let alpha = self.alpha(t, tc);

        tc.iter().enumerate().map(|(i, tc)| {

            let tr = t / tc;
            let [l, m, n] = self.0[i];
            alpha[i] * n * (m - 1. - l * m * tr.powf(n * m)) / t

        })
        .collect()
    }

}
impl std::fmt::Display for Twu91 {

    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {

        write!(f, "[l,m,n]={:?}", self.0)
    }
}

#[cfg(test)]
mod tests {
    use crate::models::cubic::{
        alpha::{AlphaOption, AlphaRecord},
        models::{CubicModels, PR78},
    };

    #[test]
    fn from_record() {
        let names = ["foo"];
        let model: CubicModels = PR78.into();
        let record = AlphaRecord::Twu91 {
            l: 0.28726,
            m: 0.83405,
            n: 2.01991,
        };

        let alpha = AlphaOption::Twu91
            .build(&names, vec![record], &model)
            .unwrap();

        assert_eq!(alpha.to_string(), "[l,m,n]=[[0.28726, 0.83405, 2.01991]]");
    }

    #[test]
    fn from_json() {
        let model: CubicModels = PR78.into();

        let json = r#"
            {
                "type": "twu91",
                "l": 0.28726,
                "m": 0.83405,
                "n": 2.01991
            }
        "#;
        let record: AlphaRecord = serde_json::from_str(json).unwrap();

        let alpha = AlphaOption::Twu91
            .build(&["foo"], vec![record], &model)
            .unwrap();

        assert_eq!(alpha.to_string(), "[l,m,n]=[[0.28726, 0.83405, 2.01991]]");
    }
}

// #[cfg(test)]
// mod tests {
//     use approx::assert_relative_eq;

//     use crate::models::cubic::{_alpha::{AlphaModel, AlphaOption, AlphaRecord, Alpha, CubicOptions}, models::{PR78}};



//     #[test]
//     fn options(){

//         let alpha = AlphaOption::Twu91;
//         let model = PR78.into();
//         let options = CubicOptions::new(alpha, model);
        
//         let r = AlphaRecord::Twu91 { l:0.28726, m:0.83405 , n:2.01991 }; 
//         let alpha = Alpha::build(&[""], vec![r], &options).unwrap();

//         let a = alpha.alpha(198.15, &[507.60])[0];
//         let s = alpha.to_string();
        
//         println!("{}",s);
//         assert_relative_eq!(1.7223476412263239, a, epsilon=1e-9);



//     }
// }
// //
