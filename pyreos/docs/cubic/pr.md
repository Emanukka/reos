# Cubic Pure Record Initializer

Parameters received as `kwargs`.

---------------

- `name`: str
    component's name
- `molar_weight`: float
    component's molar weight
- `tc`: float
    critial temperature
- `pc`: float, optional
    critical pressure
- `a`: float, optional
    attractive parameter
- `b`: float, optional
    volumetric parameter
- `alpha`: dict
  This field define the alpha parameters to be used
  to calculate α-function(T);

  Available types: `soave`, `twu91`, `soave_cpa`;

  Examples
  alpha  = {"type":"soave", "w": 0}
  alpha  = {"type":"twu91", "l":1.0, "m":2.0, "n": 3.0}