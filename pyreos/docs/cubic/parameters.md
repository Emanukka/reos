# CubicParameters

There are the following methods to initialize this object:

`from_records`, `from_json`, `from_multiple_jsons` functions

All of them must have the `config` field, which has the following fields:

- model: the cubic model to be used
  Available:
  - `srk`
  - `pr76`
  - `pr78`
- alpha: the alpha function, α(Tᵣ), to be used
  Available:
  - `soave`: α(Tᵣ)= [1 + κ(1 - √Tᵣ)]²
  - `twu91`: α(Tᵣ)= Tᵣᴺ⁽ᴹ⁻¹⁾exp[ L(1 - Tᵣᴹᴺ)]
  The default value is `soave`

The component's parameters must be consistent with the configuration chosen by the user.
Otherwise, a error will be raised