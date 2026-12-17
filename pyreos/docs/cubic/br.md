# CubicBinaryRecord initializer

Cubic Binary Record Initializer

Parameters

---------------
kwargs:
id1: str,
    name of component 1
id2: str,
    name of component 2
`kij` accepts a number for a constant coefficient or a two-element list `[a, b]` for `kij(T) = a + bT`.

Example:

```py

set1 = CubicBinaryRecord.new(id1="water", id2="carbon dioxide", kij=[0.1, 0.01])
set2 = CubicBinaryRecord.new(id1="water", id2="carbon dioxide", kij=0.2)

```
