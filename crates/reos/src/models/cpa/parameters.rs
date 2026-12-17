use std::collections::HashMap;
use serde::{Deserialize, Serialize};

use crate::models::associative::parameters::*;

use crate::models::cpa::rdf::{RDF, RDFcpa, RDFmodel, RDFmodelOption};
use crate::models::cubic::binary::CubicBinaryRecord;
use crate::models::cubic::config::CubicConfig;
use crate::models::cubic::models::{CubicModel, SRK};
use crate::models::cubic::{parameters::CubicParameters, pure::CubicPureRecord};
use crate::parameters::Parameters;


#[derive(Serialize,Deserialize, Debug, Clone)]
pub struct CPAPureRecord{
    #[serde(flatten)]
    pub c:CubicPureRecord,
    #[serde(flatten)]
    pub a:AssociationPureRecord

}

impl CPAPureRecord{

    pub fn new(c:CubicPureRecord,a:AssociationPureRecord)->Self{
        Self { c, a }
    }

}


#[derive(Clone)]
pub struct CPAParameters{
    pub cubic: CubicParameters, 
    pub assoc: AssociativeParameters,
    pub rdf: RDFcpa,
}

#[derive(Serialize,Deserialize,Clone,Debug)]
pub struct CPABinaryRecord {
    #[serde(flatten)]
    pub association: Option<AssociationBinaryRecord>,
    #[serde(flatten)]
    pub cubic: Option<CubicBinaryRecord>,
}

#[derive(Serialize,Deserialize)]
pub struct CPAConfig{

    pub rdf_model: RDFmodelOption,
    pub cubic_options: CubicConfig
}


impl CPABinaryRecord{

    pub fn new(c: Option<CubicBinaryRecord>, a: Option<AssociationBinaryRecord>) -> Self {
        Self { cubic:c, association:a }
    }

    pub fn full(c:CubicBinaryRecord, a:AssociationBinaryRecord)->Self{
        
        Self::new(Some(c), Some(a))
    }

    pub fn only_c(c:CubicBinaryRecord)->Self{
        
        Self::new(Some(c), None)
    }

    pub fn only_a(a:AssociationBinaryRecord)->Self{
        
        Self::new(None, Some(a))
    }

}





impl Parameters for CPAParameters {

    type Pure = CPAPureRecord;
    type Binary = CPABinaryRecord;
    type Config = CPAConfig;

    fn from_raw(pure:Vec<Self::Pure>, binary: crate::parameters::BinaryMap<Self::Binary>, properties:crate::parameters::Properties, config: Self::Config) -> Result<Self, Box<dyn std::error::Error>> {
        
        let n = pure.len();

        let mut c_pure= Vec::with_capacity(n);
        let mut a_pure = Vec::with_capacity(n);

        let mut c_binary = HashMap::new();
        let mut a_binary = HashMap::new();
        
        for (key, b) in binary {
            if let Some(cubic) = b.cubic {
                c_binary.insert(key, cubic);
            }
            if let Some(association) = b.association {
                a_binary.insert(key, association);
            }
        }
        for record in pure{
            c_pure.push(record.c);
            a_pure.push(record.a);
        }

        let cubic = CubicParameters::from_raw(c_pure, c_binary, properties.clone(), config.cubic_options)?;
        let assoc = AssociativeParameters::from_raw(a_pure, a_binary, properties, ())?;
        let rdf_model: RDF = config.rdf_model.into();


        let rdf = RDFcpa { 
            b: cubic.bij.diag().to_owned(),
            // bij: cubic.bij.clone(),
            model: rdf_model };
            
        Ok(CPAParameters{
            cubic,
            assoc,
            rdf
        })

    }

    fn properties(&self)->&crate::parameters::Properties {
        self.cubic.properties()
    }
}

impl std::fmt::Display for CPAPureRecord {

    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        
        write!(f, "CPAPureRecord(cubic={}, assoc={})", self.c, self.a)
        
    }
}

impl Default for CPAConfig {

    fn default() -> Self {
        
        let rdf_model = RDFmodelOption::default();
        let cubic_options = CubicConfig::classic_soave(CubicModel::SRK(SRK));
        Self { rdf_model, cubic_options }
    }
    
}

impl std::fmt::Display for CPABinaryRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {

        write!(f, "CPABinaryRecord(\ncubic=")?;
        match &self.cubic {
            Some(cubic) => write!(f, "{cubic}"),
            None => write!(f, "None"),
        }?;
        write!(f, "\n assoc=")?;
        match &self.association {
            Some(association) => write!(f, "{association}"),
            None => write!(f, "None"),
        }?;
        write!(f, "\n)")
    }
}

impl std::fmt::Display for CPAParameters {
    
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {

        write!(f, "CPAParameters(\n  rdf_model='{}',\n  {},\n  {}\n)", self.rdf.model.to_string(),self.cubic, self.assoc,  )

    }

}
