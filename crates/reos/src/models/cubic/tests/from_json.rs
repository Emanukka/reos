use approx::assert_relative_eq;
use ndarray::array;


use crate::models::cubic::Cubic;
use crate::models::cubic::models::{CubicModel, PR78, SRK};
use crate::parameters::{PureRecord, BinaryRecord,Parameters};
use crate::residual::Residual;
use super::super::parameters::{CubicPureRecord, CubicParameters};
use super::super::binary::CubicBinaryRecord;
use super::super::options::*;


use super::recipes::{water_co2_bip,water_co2_bip_regressed};


mod from_classic{
    
    use super::*;

    #[test]
    fn water_co2_pr78_from_json() {

        let s = r#"{
        "tc": 647.1,
        "pc": 220.55e5,
        "alpha": { "type": "soave", "w": 0.345 }
    }"#;
        // println!("{}",s);
        
        let water: CubicPureRecord = serde_json::from_str(s).unwrap();
        
        println!("{}", &water);

        let s = r#"{
        "tc": 304.2,
        "pc": 73.83e5,
        "alpha": { "type": "soave", "w": 0.224 }
    }"#;
        // println!("{}",s);
        
        let co2: CubicPureRecord = serde_json::from_str(s).unwrap();
        
        println!("{}", &co2);

        let s = r#"
        {
            "kij": [0.01, 0.0005]
        }
        "#;

        let mb: CubicBinaryRecord = serde_json::from_str(s).unwrap();
        println!("{}",&mb);

        let pr1 = PureRecord::new(0., "water", water);
        let pr2 = PureRecord::new(0., "carbon dioxide", co2);

        let br = BinaryRecord::new(mb, "water", "carbon dioxide");
        
        // let options = CubicOptions::new(PR78.into(), Alpha::soave(), MixingRule::default());
        let options = CubicOptions::classic_soave(CubicModel::PR78(PR78));

        let p = CubicParameters::new(vec![pr1, pr2], vec![br], options).unwrap();

        let cub = Cubic::from(p);
        let reff = water_co2_bip(); 
        let t = 298.15;
        let d= 38.082099077791675;
        let x = &array![0.6, 0.4];


        assert_relative_eq!(cub.df_dt(t, d, x), reff.df_dt(t, d, x))
        // }
    }

}

mod from_regressed{
    use crate::models::cubic::models::{CubicModel, PR78};

use super::*;

    #[test]
    fn water_co2_pr78_from_json() {

        let s = r#"{
            "a0":   0.12277,
            "b":    0.0145e-3,
            "alpha": { "type": "soave_cpa", "c1": 0.6736 },
            "tc":   647.14
        }"#;
        
        let water: CubicPureRecord = serde_json::from_str(s).unwrap();
        
        println!("{}", &water);

        let s = r#"{
            "a0":   0.35079,
            "b":    0.0272e-3,
            "alpha": { "type": "soave_cpa", "c1": 0.7602 },
            "tc":   304.12
        }"#;
        // println!("{}",s);
        
        let co2: CubicPureRecord = serde_json::from_str(s).unwrap();
        
        println!("{}", &co2);

        let s = r#"
        {
            "kij": [0.01, 0.0005]
        }
        "#;

        let mb: CubicBinaryRecord = serde_json::from_str(s).unwrap();
        println!("{}",&mb);

        let pr1 = PureRecord::new(0., "water", water);
        let pr2 = PureRecord::new(0., "carbon dioxide", co2);

        let br = BinaryRecord::new(mb, "water", "carbon dioxide");
        
        // let options = CubicOptions::new(PR78.into(), Alpha::soave(), MixingRule::default());
        let options = CubicOptions::classic_soave(CubicModel::PR78(PR78));

        let p = CubicParameters::new(vec![pr1, pr2], vec![br], options).unwrap();

        println!("{}",p);
        let cub = Cubic::from(p);
        let reff = water_co2_bip_regressed(); 
        let t = 298.15;
        let d= 38.082099077791675;
        let x = &array![0.6, 0.4];


        assert_relative_eq!(cub.df_dt(t, d, x), reff.df_dt(t, d, x))
        // }
    }   
}
#[test]
fn options(){

    let options = CubicOptions::classic_soave(CubicModel::SRK(SRK));

    let s = r#"
    {
        "cubic_model": "srk",
        "alpha_model": "soave"
    }
    "#;

    assert_eq!(options, serde_json::from_str(s).unwrap());

    let options = CubicOptions::classic_soave(CubicModel::PR78(PR78));

    let s = r#"
    {
        "model": "pr78",
        "alpha": "soave"
    }
    "#;

    assert_eq!(options, serde_json::from_str(s).unwrap());

    let options = CubicOptions::classic(CubicModel::PR78(PR78), AlphaOption::Twu91);

    let s = r#"
    {
        "cubic_model": "pr78",
        "alpha_model": "twu91"
    }
    "#;

    assert_eq!(options, serde_json::from_str(s).unwrap());

    // assert_eq!(options, classic_soave_srk); 
}