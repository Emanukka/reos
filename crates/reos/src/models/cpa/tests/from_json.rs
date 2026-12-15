use crate::models::associative::combining_rule::CombiningRuleOption;
use crate::models::associative::parameters::AssociationBinaryRecord;
use crate::models::cpa::Binary;
use crate::models::cpa::parameters::CPABinaryRecord;
use crate::models::cubic::binary::{CubicBinaryRecord, Kij};


#[test]
fn water_co2_binary() {
    let c = CubicBinaryRecord { kij: Kij::Linear(-0.15508, 0.000877) };
    let a = AssociationBinaryRecord::AssocRule(CombiningRuleOption::MCR1 { kappa: 0.9 });
    let tgt = CPABinaryRecord::full(c, a);

    let json = r#"{"kij": [-0.15508, 0.000877], "assoc_rule": {"mcr1": {"kappa": 0.9}}}"#;
    let record: CPABinaryRecord = serde_json::from_str(json).unwrap();
    assert_eq!(record.to_string(), tgt.to_string());
}

#[test]
fn accepts_missing_binary_parameters() {
    let association_only: Binary = serde_json::from_str(
        r#"{"id1": "water", "id2": "ethanol", "assoc_rule": "ecr"}"#,
    ).unwrap();
    let association_only = association_only.model_record;
    assert!(association_only.cubic.is_none());
    assert!(matches!(
        association_only.association,
        Some(AssociationBinaryRecord::AssocRule(CombiningRuleOption::ECR))
    ));

    let cubic_only: Binary = serde_json::from_str(
        r#"{"id1": "water", "id2": "methane", "kij": 0.1}"#,
    ).unwrap();
    let cubic_only = cubic_only.model_record;
    assert_eq!(cubic_only.cubic.unwrap().kij, Kij::Cons(0.1));
    assert!(cubic_only.association.is_none());
}

#[test]
fn ignores_invalid_kij() {
    let json = r#"{
        "id1": "water",
        "id2": "carbon dioxide",
        "kij": {"a": -0.15508, "b": 0.000877},
        "assoc_rule": {"mcr1": {"kappa": 0.1836}}
    }"#;
    let record: Binary = serde_json::from_str(json).unwrap();
    assert!(record.model_record.cubic.is_none());
    assert!(matches!(
        record.model_record.association,
        Some(AssociationBinaryRecord::AssocRule(CombiningRuleOption::MCR1 { kappa: 0.1836 }))
    ));
}
