///|
pub const POLYNOMIAL_MAX_LENGTH : Int = 31

///|
pub const FIELD_SYMBOL_MAX : Int = 31

///|
pub let _EXP_TABLE : FixedArray[Int] = [
  0x1, 0x2, 0x4, 0x8, 0x10, 0x5, 0xa, 0x14, 0xd, 0x1a, 0x11, 0x7, 0xe, 0x1c, 0x1d,
  0x1f, 0x1b, 0x13, 0x3, 0x6, 0xc, 0x18, 0x15, 0xf, 0x1e, 0x19, 0x17, 0xb, 0x16,
  0x9, 0x12, 0x1, 0x2, 0x4, 0x8, 0x10, 0x5, 0xa, 0x14, 0xd, 0x1a, 0x11, 0x7, 0xe,
  0x1c, 0x1d, 0x1f, 0x1b, 0x13, 0x3, 0x6, 0xc, 0x18, 0x15, 0xf, 0x1e, 0x19, 0x17,
  0xb, 0x16, 0x9, 0x12,
]

///|
pub let _LOG_TABLE : FixedArray[Int] = [
  0x0, 0x0, 0x1, 0x12, 0x2, 0x5, 0x13, 0xb, 0x3, 0x1d, 0x6, 0x1b, 0x14, 0x8, 0xc,
  0x17, 0x4, 0xa, 0x1e, 0x11, 0x7, 0x16, 0x1c, 0x1a, 0x15, 0x19, 0x9, 0x10, 0xd,
  0xe, 0x18, 0xf,
]

///|
pub fn gf_add(x : Int, y : Int) -> Int {
  x ^ y
}

///|
pub fn gf_sub(x : Int, y : Int) -> Int {
  x ^ y
}

///|
pub fn gf_mul(x : Int, y : Int) -> Int {
  if x == 0 || y == 0 {
    0
  } else {
    let log_x = _LOG_TABLE[x]
    let log_y = _LOG_TABLE[y]
    _EXP_TABLE[log_x + log_y]
  }
}

///|
pub fn gf_div(x : Int, y : Int) -> Int {
  if y == 0 {
    abort("division by zero in GF(2^5)")
  }
  if x == 0 {
    0
  } else {
    let log_x = _LOG_TABLE[x]
    let log_y = _LOG_TABLE[y]
    let modulus = 31
    let index = (log_x + modulus - log_y) % modulus
    _EXP_TABLE[index]
  }
}

///|
pub fn gf_pow(x : Int, power : Int) -> Int {
  if x == 0 {
    0
  } else {
    let modulus = 31
    let mut exponent = _LOG_TABLE[x] * power % modulus
    if exponent < 0 {
      exponent += modulus
    }
    _EXP_TABLE[exponent]
  }
}

///|
pub fn gf_inverse(x : Int) -> Int {
  if x == 0 {
    abort("inverse of zero is undefined in GF(2^5)")
  }
  _EXP_TABLE[31 - _LOG_TABLE[x]]
}

///|
fn zero_array(len : Int) -> Array[Int] {
  let result : Array[Int] = []
  for i = 0; i < len; i = i + 1 {
    result.push(0)
  }
  result
}

///|
fn array_from_view(view : ArrayView[Int]) -> Array[Int] {
  let result : Array[Int] = []
  for value in view {
    result.push(value)
  }
  result
}

///|
fn copy_into(target : Array[Int], start : Int, source : ArrayView[Int]) -> Unit {
  let len = source.length()
  for i = 0; i < len; i = i + 1 {
    target[start + i] = source[i]
  }
}

///|
pub fn poly_scale(poly : ArrayView[Int], factor : Int) -> Array[Int] {
  let result = array_from_view(poly)
  poly_scale_assign(result, factor)
  result
}

///|
pub fn poly_scale_assign(poly : Array[Int], factor : Int) -> Unit {
  let len = poly.length()
  for i = 0; i < len; i = i + 1 {
    poly[i] = gf_mul(poly[i], factor)
  }
}

///|
pub fn poly_add(lhs : ArrayView[Int], rhs : ArrayView[Int]) -> Array[Int] {
  let lhs_len = lhs.length()
  let rhs_len = rhs.length()
  if lhs_len == 0 {
    return array_from_view(rhs)
  }
  if rhs_len == 0 {
    return array_from_view(lhs)
  }
  let result_len = if lhs_len > rhs_len { lhs_len } else { rhs_len }
  let result = zero_array(result_len)
  for i = 0; i < lhs_len; i = i + 1 {
    result[i + result_len - lhs_len] = lhs[i]
  }
  for i = 0; i < rhs_len; i = i + 1 {
    let idx = i + result_len - rhs_len
    result[idx] = result[idx] ^ rhs[i]
  }
  result
}

///|
pub fn poly_mul(lhs : ArrayView[Int], rhs : ArrayView[Int]) -> Array[Int] {
  let lhs_len = lhs.length()
  let rhs_len = rhs.length()
  if lhs_len == 0 || rhs_len == 0 {
    return []
  }
  let result = zero_array(lhs_len + rhs_len - 1)
  for j = 0; j < rhs_len; j = j + 1 {
    let rhs_coeff = rhs[j]
    for i = 0; i < lhs_len; i = i + 1 {
      let idx = i + j
      result[idx] = result[idx] ^ gf_mul(lhs[i], rhs_coeff)
    }
  }
  result
}

///|
pub fn poly_div(
  dividend : ArrayView[Int],
  divisor : ArrayView[Int],
) -> (Array[Int], Array[Int]) {
  let dividend_len = dividend.length()
  let divisor_len = divisor.length()
  if divisor_len == 0 {
    abort("division by zero polynomial")
  }
  let remainder = array_from_view(dividend)
  if dividend_len < divisor_len {
    return ([], remainder)
  }
  let divisor_degree = divisor_len - 1
  let limit = dividend_len - divisor_degree
  for i = 0; i < limit; i = i + 1 {
    let coef = remainder[i]
    if coef != 0 {
      for j = 1; j < divisor_len; j = j + 1 {
        let divisor_coeff = divisor[j]
        if divisor_coeff != 0 {
          remainder[i + j] = remainder[i + j] ^ gf_mul(divisor_coeff, coef)
        }
      }
    }
  }
  let separator = dividend_len - divisor_degree
  (
    array_from_view(remainder[0:separator]),
    array_from_view(remainder[separator:remainder.length()]),
  )
}

///|
pub fn poly_eval(poly : ArrayView[Int], x : Int) -> Int {
  let len = poly.length()
  if len == 0 {
    return 0
  }
  let mut acc = poly[0]
  for i = 1; i < len; i = i + 1 {
    acc = gf_mul(acc, x) ^ poly[i]
  }
  acc
}

///|
pub fn poly_reverse(poly : ArrayView[Int]) -> Array[Int] {
  let len = poly.length()
  let result = zero_array(len)
  for i = 0; i < len; i = i + 1 {
    result[i] = poly[len - 1 - i]
  }
  result
}

///|
pub fn poly_trim_leading_zeros(poly : ArrayView[Int]) -> Array[Int] {
  let len = poly.length()
  let mut index = 0
  while index < len && poly[index] == 0 {
    index = index + 1
  }
  array_from_view(poly[index:len])
}

///|
fn is_all_zero(values : ArrayView[Int]) -> Bool {
  let len = values.length()
  let mut result = true
  for i = 0; i < len; i = i + 1 {
    if values[i] != 0 {
      result = false
      break
    }
  }
  result
}

///|
pub struct Buffer {
  poly : Array[Int]
  data_len : Int
} derive(Show, ToJson, Eq)

///|
fn Buffer::from_polynom(poly : Array[Int], data_len : Int) -> Buffer {
  Buffer::{ poly, data_len }
}

///|
fn Buffer::from_slice(slice : ArrayView[Int], data_len : Int) -> Buffer {
  Buffer::{ poly: array_from_view(slice), data_len }
}

///|
fn Buffer::len(self : Buffer) -> Int {
  self.poly.length()
}

///|
fn Buffer::data(self : Buffer) -> ArrayView[Int] {
  self.poly[0:self.data_len]
}

///|
fn Buffer::ecc(self : Buffer) -> ArrayView[Int] {
  self.poly[self.data_len:self.poly.length()]
}

///|
fn Buffer::get(self : Buffer, index : Int) -> Int {
  self.poly[index]
}

///|
fn Buffer::set(self : Buffer, index : Int, value : Int) -> Unit {
  self.poly[index] = value
}

///|
fn Buffer::as_slice(self : Buffer) -> ArrayView[Int] {
  self.poly[:]
}

///|
pub enum UsageError {
  InvalidEcc
  InvalidDataLen
  InvalidMessageLenForEcc
  InvalidCombinedLen
  InvalidSymbol
  InvalidErasePos
} derive(Show, Eq)

///|
pub fn invalid_ecc() -> UsageError {
  UsageError::InvalidEcc
}

///|
fn invalid_data_len() -> UsageError {
  UsageError::InvalidDataLen
}

///|
fn invalid_data_len_for_ecc() -> UsageError {
  UsageError::InvalidMessageLenForEcc
}

///|
fn invalid_combined_len() -> UsageError {
  UsageError::InvalidCombinedLen
}

///|
fn invalid_symbol() -> UsageError {
  UsageError::InvalidSymbol
}

///|
fn invalid_erase_pos() -> UsageError {
  UsageError::InvalidErasePos
}

///|
pub enum CorrectionError {
  TooManyErrors
  Usage(UsageError)
} derive(Show, Eq)

///|
fn from_usage(err : UsageError) -> CorrectionError {
  CorrectionError::Usage(err)
}

///|
fn check_message(
  msg : ArrayView[Int],
  ecc_len : Int,
) -> Result[Unit, UsageError] {
  let len = msg.length()
  if len > POLYNOMIAL_MAX_LENGTH {
    return Err(invalid_data_len())
  }
  if len < ecc_len {
    return Err(invalid_data_len_for_ecc())
  }
  for symbol in msg {
    if symbol < 0 || symbol > FIELD_SYMBOL_MAX {
      return Err(invalid_symbol())
    }
  }
  Ok(())
}

///|
fn generator_poly(ecc_len : Int) -> Array[Int] {
  let mut gen : Array[Int] = [1]
  let factor : Array[Int] = [1, 0]
  for i = 0; i < ecc_len; i = i + 1 {
    factor[1] = gf_pow(2, i)
    gen = poly_mul(gen[:], factor[:])
  }
  gen
}
