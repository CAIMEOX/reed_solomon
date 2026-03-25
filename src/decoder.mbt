///|
pub struct Decoder {
  ecc_len : Int
} derive(Show, ToJson, Eq)

///|
fn Decoder::new(ecc_len : Int) -> Decoder {
  Decoder::{ ecc_len, }
}

///|
fn Decoder::calc_syndromes(self : Decoder, msg : ArrayView[Int]) -> Array[Int] {
  let synd = zero_array(self.ecc_len + 1)
  for i = 0; i < self.ecc_len; i = i + 1 {
    synd[i + 1] = poly_eval(msg, gf_pow(2, i))
  }
  synd
}

///|
fn Decoder::find_errata_locator(
  _self : Decoder,
  error_pos : ArrayView[Int],
) -> Array[Int] {
  let mut e_loc : Array[Int] = [1]
  let add_rhs : Array[Int] = [0, 0]
  let add_lhs : Array[Int] = [1]
  for pos in error_pos {
    add_rhs[0] = gf_pow(2, pos)
    e_loc = poly_mul(e_loc[:], poly_add(add_lhs[:], add_rhs[:])[:])
  }
  e_loc
}

///|
fn Decoder::find_error_evaluator(
  _self : Decoder,
  synd : ArrayView[Int],
  err_loc : ArrayView[Int],
  symbol_count : Int,
) -> Array[Int] {
  let divisor = zero_array(symbol_count + 2)
  divisor[0] = 1
  let (_, remainder) = poly_div(poly_mul(synd, err_loc)[:], divisor[:])
  remainder
}

///|
fn Decoder::correct_errata(
  self : Decoder,
  msg : ArrayView[Int],
  synd : ArrayView[Int],
  err_pos : ArrayView[Int],
) -> (Array[Int], Int) {
  let msg_len = msg.length()
  let coef_pos = zero_array(err_pos.length())
  for i = 0; i < err_pos.length(); i = i + 1 {
    coef_pos[i] = msg_len - 1 - err_pos[i]
  }
  let err_loc = self.find_errata_locator(coef_pos[:])
  let synd_array = array_from_view(synd)
  let err_eval_tmp = self.find_error_evaluator(
    poly_reverse(synd_array[:])[:],
    err_loc[:],
    err_loc.length() - 1,
  )
  let err_eval = poly_reverse(err_eval_tmp[:])
  let err_eval_rev = poly_reverse(err_eval[:])
  let x : Array[Int] = []
  for value in coef_pos {
    let l = 31 - value
    x.push(gf_pow(2, -l))
  }
  let e = zero_array(msg_len)
  let mut fixed = 0
  for i = 0; i < x.length(); i = i + 1 {
    let xi = x[i]
    let _Xi_inv = gf_inverse(xi)
    let err_loc_prime_tmp : Array[Int] = []
    for j = 0; j < x.length(); j = j + 1 {
      if j != i {
        err_loc_prime_tmp.push(gf_sub(1, gf_mul(_Xi_inv, x[j])))
      }
    } nobreak {
      ()
    }
    let mut err_loc_prime = 1
    for k = 0; k < err_loc_prime_tmp.length(); k = k + 1 {
      err_loc_prime = gf_mul(err_loc_prime, err_loc_prime_tmp[k])
    } nobreak {
      ()
    }
    let mut y = poly_eval(err_eval_rev[:], _Xi_inv)
    y = gf_mul(gf_pow(xi, 1), y)
    let magnitude = gf_div(y, err_loc_prime)
    let index = err_pos[i]
    e[index] = magnitude
    fixed = fixed + 1
  }
  (poly_add(msg, e[:]), fixed)
}

///|
fn Decoder::find_error_locator(
  self : Decoder,
  synd : ArrayView[Int],
  erase_loc : ArrayView[Int]?,
  erase_count : Int,
) -> Result[Array[Int], CorrectionError] {
  let mut err_loc : Array[Int] = []
  let mut old_loc : Array[Int] = []
  match erase_loc {
    Some(loc) => {
      err_loc = array_from_view(loc)
      old_loc = array_from_view(loc)
    }
    None => {
      err_loc = [1]
      old_loc = [1]
    }
  }
  let synd_len = synd.length()
  let synd_shift = if synd_len > self.ecc_len {
    synd_len - self.ecc_len
  } else {
    0
  }
  let iterations = self.ecc_len - erase_count
  for i = 0; i < iterations; i = i + 1 {
    let _K = if erase_loc is Some(_) {
      erase_count + i + synd_shift
    } else {
      i + synd_shift
    }
    let mut delta = synd[_K]
    let err_loc_len = err_loc.length()
    for j = 1; j < err_loc_len; j = j + 1 {
      let index = err_loc_len - j - 1
      delta = delta ^ gf_mul(err_loc[index], synd[_K - j])
    } nobreak {
      ()
    }
    old_loc.push(0)
    if delta != 0 {
      if old_loc.length() > err_loc.length() {
        let new_loc = poly_scale(old_loc[:], delta)
        old_loc = poly_scale(err_loc[:], gf_inverse(delta))
        err_loc = new_loc
      }
      err_loc = poly_add(err_loc[:], poly_scale(old_loc[:], delta)[:])
    }
  }
  let trimmed = poly_trim_leading_zeros(err_loc[:])
  let mut errs = trimmed.length() - 1
  if erase_count > errs {
    errs = erase_count
  } else {
    errs = (errs - erase_count) * 2 + erase_count
  }
  if errs > self.ecc_len {
    Err(CorrectionError::TooManyErrors)
  } else {
    Ok(trimmed)
  }
}

///|
fn Decoder::find_errors(
  _self : Decoder,
  err_loc : ArrayView[Int],
  msg_len : Int,
) -> Result[Array[Int], CorrectionError] {
  let errs = err_loc.length() - 1
  let err_pos : Array[Int] = []
  for i = 0; i < msg_len; i = i + 1 {
    if poly_eval(err_loc, gf_pow(2, i)) == 0 {
      err_pos.push(msg_len - 1 - i)
    }
  }
  if err_pos.length() != errs {
    Err(CorrectionError::TooManyErrors)
  } else {
    Ok(err_pos)
  }
}

///|
fn Decoder::forney_syndromes(
  _self : Decoder,
  synd : ArrayView[Int],
  erase_pos : ArrayView[Int],
  msg_len : Int,
) -> Array[Int] {
  let erase_pos_rev = zero_array(erase_pos.length())
  for i = 0; i < erase_pos.length(); i = i + 1 {
    erase_pos_rev[i] = msg_len - 1 - erase_pos[i]
  }
  let fsynd = array_from_view(synd[1:synd.length()])
  for pos in erase_pos_rev {
    let x = gf_pow(2, pos)
    let limit = fsynd.length() - 1
    for j = 0; j < limit; j = j + 1 {
      fsynd[j] = gf_mul(fsynd[j], x) ^ fsynd[j + 1]
    }
  }
  fsynd
}

///|
fn Decoder::correct_err_count(
  self : Decoder,
  msg : ArrayView[Int],
  erase_pos : Array[Int]?,
) -> Result[(Buffer, Int), CorrectionError] {
  match check_message(msg, self.ecc_len) {
    Ok(_) => ()
    Err(err) => return Err(from_usage(err))
  }
  let working = array_from_view(msg)
  let msg_len = working.length()
  let data_len = msg_len - self.ecc_len
  let erase_positions : Array[Int] = match erase_pos {
    Some(pos) => {
      if pos.length() > self.ecc_len {
        return Err(CorrectionError::TooManyErrors)
      }
      for value in pos {
        if value < 0 || value >= msg_len {
          return Err(from_usage(invalid_erase_pos()))
        }
      }
      for value in pos {
        working[value] = 0
      }
      pos
    }
    None => []
  }
  let synd = self.calc_syndromes(working[:])
  if is_all_zero(synd[:]) {
    return Ok((Buffer::from_polynom(working, data_len), 0))
  }
  let fsynd = self.forney_syndromes(synd[:], erase_positions[:], msg_len)
  let err_loc = match
    self.find_error_locator(fsynd[:], None, erase_positions.length()) {
    Ok(loc) => loc
    Err(err) => return Err(err)
  }
  let err_pos = match self.find_errors(poly_reverse(err_loc[:])[:], msg_len) {
    Ok(pos) => pos
    Err(err) => return Err(err)
  }
  for value in erase_positions {
    err_pos.push(value)
  }
  let (corrected, fixed) = self.correct_errata(working[:], synd[:], err_pos[:])
  match self.is_corrupted(corrected[:]) {
    Ok(true) => Err(CorrectionError::TooManyErrors)
    Ok(false) => Ok((Buffer::from_polynom(corrected, data_len), fixed))
    Err(err) => Err(from_usage(err))
  }
}

///|
fn Decoder::correct(
  self : Decoder,
  msg : ArrayView[Int],
  erase_pos : Array[Int]?,
) -> Result[Buffer, CorrectionError] {
  match self.correct_err_count(msg, erase_pos) {
    Ok((buffer, _count)) => Ok(buffer)
    Err(err) => Err(err)
  }
}

///|
fn Decoder::is_corrupted(
  self : Decoder,
  msg : ArrayView[Int],
) -> Result[Bool, UsageError] {
  match check_message(msg, self.ecc_len) {
    Ok(_) => ()
    Err(err) => return Err(err)
  }
  for i = 0; i < self.ecc_len; i = i + 1 {
    if poly_eval(msg, gf_pow(2, i)) != 0 {
      return Ok(true)
    }
  }
  Ok(false)
}

///|
pub fn correct_err_count(
  msg : ArrayView[Int],
  ecc_len : Int,
  erase_pos : Array[Int]?,
) -> Result[(Buffer, Int), CorrectionError] {
  if ecc_len < 0 || ecc_len > POLYNOMIAL_MAX_LENGTH - 1 {
    return Err(from_usage(invalid_ecc()))
  }
  Decoder::new(ecc_len).correct_err_count(msg, erase_pos)
}

///|
pub fn correct(
  msg : ArrayView[Int],
  ecc_len : Int,
  erase_pos : Array[Int]?,
) -> Result[Buffer, CorrectionError] {
  if ecc_len < 0 || ecc_len > POLYNOMIAL_MAX_LENGTH - 1 {
    return Err(from_usage(invalid_ecc()))
  }
  Decoder::new(ecc_len).correct(msg, erase_pos)
}

///|
pub fn is_corrupted(
  msg : ArrayView[Int],
  ecc_len : Int,
) -> Result[Bool, UsageError] {
  if ecc_len < 0 || ecc_len > POLYNOMIAL_MAX_LENGTH - 1 {
    return Err(invalid_ecc())
  }
  Decoder::new(ecc_len).is_corrupted(msg)
}
