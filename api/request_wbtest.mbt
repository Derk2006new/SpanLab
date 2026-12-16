///|
test "Fail closed for ambiguous, misspelled and fractional inputs" {
  for
    request in [
      "{\"operation\":\"spectrum\",\"operation\":\"section\"}", "{\"operation\":\"static\",\"model\":{\"nodes\":[],\"members\":[],\"springs\":[],\"supports\":[{\"dof\":1.5,\"value\":0}]}}",
      "{\"operation\":\"section\",\"shape\":{\"outer\":[],\"holes\":[],\"inner\":[]}}",
      "{\"operation\":\"static\",\"loads\":[]}", "[]",
    ] {
    assert_true(analyze(request).contains("\"ok\":false"))
  }
  assert_true(
    analyze(
      "{\"operation\":\"section\",\"shape\":{\"outer\":[{\"x\":0,\"y\":0},{\"x\":1,\"y\":0},{\"x\":1,\"y\":1}],\"holes\":[]}}",
    ).contains("\"ok\":true"),
  )
}
