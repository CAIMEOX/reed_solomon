///|
test "buffer helpers provide basic access" {
  let content : Array[Int] = [9, 8, 7, 6]
  let buffer = Buffer::from_slice(content[:], 2)
  assert_eq(buffer.len(), content.length())
  assert_eq(buffer.get(0), 9)
  buffer.set(0, 5)
  let expected : Array[Int] = [5, 8]
  assert_eq(buffer.data()[:], expected[:])
}

///|
test "encode computes expected ecc" {
  let data : Array[Int] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19,
  ]
  let result = encode(data[:], 8)
  match result {
    Ok(buffer) => {
      let expected_ecc : Array[Int] = [5, 10, 26, 18, 9, 22, 13, 21]
      assert_eq(buffer.data()[:], data[:])
      assert_eq(buffer.ecc()[:], expected_ecc[:])
    }
    Err(_) => fail("encode returned error")
  }
}

///|
test "correct repairs message" {
  let data : Array[Int] = [1, 2, 3, 4]
  let ecc_len = 4
  let encoded = match encode(data[:], ecc_len) {
    Ok(buffer) => buffer
    Err(_) => fail("encode returned error for correct test")
  }
  let corrupted = array_from_view(encoded.as_slice())
  corrupted[2] = 1
  corrupted[3] = 2
  let repaired = match correct(corrupted[:], ecc_len, Some([3])) {
    Ok(buffer) => buffer
    Err(_) => fail("correct returned error")
  }
  assert_eq(repaired.data()[:], data[:])
  assert_eq(repaired.ecc().length(), ecc_len)
}

///|
test "is_corrupted identifies errors" {
  let data : Array[Int] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
  let ecc_len = 8
  let encoded = match encode(data[:], ecc_len) {
    Ok(buffer) => buffer
    Err(_) => fail("encode returned error for is_corrupted test")
  }
  assert_eq(
    match is_corrupted(encoded.as_slice(), ecc_len) {
      Ok(flag) => flag
      Err(_) => fail("is_corrupted errored on clean codeword")
    },
    false,
  )
  let corrupted = array_from_view(encoded.as_slice())
  corrupted[5] = 1
  assert_eq(
    match is_corrupted(corrupted[:], ecc_len) {
      Ok(flag) => flag
      Err(_) => fail("is_corrupted errored on corrupted message")
    },
    true,
  )
}

///|
test "correct_err_count reports number of fixes" {
  let data : Array[Int] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
  let ecc_len = 10
  let encoded = match encode(data[:], ecc_len) {
    Ok(buffer) => buffer
    Err(_) => fail("encode returned error for correct_err_count test")
  }
  let corrupted = array_from_view(encoded.as_slice())
  corrupted[0] = 31
  corrupted[3] = 31
  match correct_err_count(corrupted[:], ecc_len, None) {
    Ok((buffer, count)) => {
      assert_eq(count, 2)
      assert_eq(buffer.data()[:], data[:])
    }
    Err(_) => fail("correct_err_count returned error")
  }
}
