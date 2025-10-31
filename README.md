# Reed-Solomon in MoonBit

This package mirrors the Rust crate in MoonBit. It encodes data blocks over
$GF(2^5)$ and provides helpers to detect and correct transmission errors.

## Quick Start

```moonbit
let data : Array[Int] = [0, 1, 2, 3, 4, 5]
let ecc = 8
let encoded = @rs.encode(data, ecc)

let corrupted = encoded.as_slice().to_array()
corrupted[0] = 31
corrupted[4] = 15

let repaired = @rs.correct(corrupted, ecc)
```
