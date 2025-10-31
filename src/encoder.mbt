///|
pub struct Encoder {
  generator : Array[Int]
  generator_logs : Array[Int]
} derive(Show, ToJson, Eq)

///|
fn Encoder::new(ecc_len : Int) -> Encoder {
  let generator = generator_poly(ecc_len)
  let len = generator.length()
  let generator_logs = zero_array(len)
  for i = 0; i < len; i = i + 1 {
    generator_logs[i] = _LOG_TABLE[generator[i]]
  }
  Encoder::{ generator, generator_logs }
}

///|
fn Encoder::ecc_len(self : Encoder) -> Int {
  self.generator.length() - 1
}

///|
fn Encoder::encode(
  self : Encoder,
  data : ArrayView[Int],
) -> Result[Buffer, UsageError] {
  let data_len = data.length()
  if data_len > POLYNOMIAL_MAX_LENGTH {
    return Err(invalid_data_len())
  }
  let ecc_len = self.ecc_len()
  if data_len + ecc_len > POLYNOMIAL_MAX_LENGTH {
    return Err(invalid_combined_len())
  }
  for symbol in data {
    if symbol < 0 || symbol > FIELD_SYMBOL_MAX {
      return Err(invalid_symbol())
    }
  }
  let data_out = zero_array(data_len + ecc_len)
  copy_into(data_out, 0, data)
  for i = 0; i < data_len; i = i + 1 {
    let coef = data_out[i]
    if coef != 0 {
      let lcoef = _LOG_TABLE[coef]
      for j = 1; j < self.generator.length(); j = j + 1 {
        let idx = i + j
        let exp_idx = lcoef + self.generator_logs[j]
        data_out[idx] = data_out[idx] ^ _EXP_TABLE[exp_idx]
      }
    }
  }
  copy_into(data_out, 0, data)
  Ok(Buffer::from_polynom(data_out, data_len))
}

///|
pub fn encode(
  data : ArrayView[Int],
  ecc_len : Int,
) -> Result[Buffer, UsageError] {
  if ecc_len < 0 || ecc_len > POLYNOMIAL_MAX_LENGTH - 1 {
    return Err(invalid_ecc())
  }
  Encoder::new(ecc_len).encode(data)
}

