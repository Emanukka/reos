
use std::{error::Error, fmt::Display, vec};

use serde::{Deserialize, Serialize, de::DeserializeOwned};

use ndarray::{Array1, array};




#[derive(Serialize,Deserialize, Debug, Clone)]
pub struct PureRecord<M>{
    #[serde(default)]
    pub molar_weight: f64, //
    #[serde(default)]
    pub name: String,
    #[serde(flatten)]
    pub model_record: M,

}



impl<M:Display> Display for PureRecord<M> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {

        write!(f, "PureRecord(name={}, molar_weight={}, model_record={})", self.name, self.molar_weight, self.model_record)
        
    }
}

impl<M: serde::Serialize> PureRecord<M>{
    
    pub fn new<T:ToString>(molar_weight:f64,name: T, model_record: M)->Self{
        
        Self{
            molar_weight,
            model_record,
            name:name.to_string()
        }
    }


}


#[derive(Serialize,Deserialize,Debug,Clone)]
pub struct BinaryRecord<M>{
    #[serde(flatten)]
    pub model_record: M,
    pub id1: String,
    pub id2: String
}

impl<M> BinaryRecord<M>{
    
    pub fn new<T: ToString>(model_record:M, id1:T, id2:T)->Self{
        Self { model_record, id1:id1.to_string(), id2: id2.to_string() }
    }

    pub fn get_id(&self) -> (&str, &str) {
        
        (&self.id1, &self.id2)
    }
}
impl<M:Display> Display for BinaryRecord<M> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {

        write!(f, "BinaryRecord(id1={}, id2={}, model_record={})", self.id1, self.id2, self.model_record)
        
    }
}

impl<B:Serialize> BinaryRecord<B> {

    pub fn to_json(vec: Vec<Self>) -> Result<String, Box<dyn Error>> {
        let json = serde_json::to_string_pretty(&vec)?;
        Ok(json)
    }
}

// #[derive(Debug)]
// pub struct BinaryParameter<M>{
//     pub model_record: M,
//     pub id1: usize,
//     pub id2: usize
// }

// impl<M:Clone> BinaryParameter<M>{

//     pub fn new(model_record:M,id1:usize,id2:usize,)->Self{
//         BinaryParameter{
//             model_record,
//             id1,
//             id2
//         }
//     }
// }

#[derive(Debug,Clone, Serialize)]
pub struct Properties{
    pub names: Vec<String>,
    pub molar_weight: Array1<f64>
    //other things...
}

impl Default for Properties{

    fn default() -> Self {
        Properties { names: vec![], molar_weight: array![] }
    }
}

