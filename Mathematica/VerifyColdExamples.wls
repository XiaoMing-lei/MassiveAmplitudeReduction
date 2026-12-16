(* Check native contextual preparation without bundled application rows. *)
dir = DirectoryName[$InputFileName];
Block[{MassiveTensorReduction`$LoadPreparedTable = False},
  Get[FileNameJoin[{dir, "MassiveTensorReduction.m"}]]];
ref = Import[FileNameJoin[{DirectoryName[dir], "examples", "reference.json"}], "RawJSON"];
currentN = None;
passed = True;
cases = Switch[Environment["MTR_VERIFY_CASE"], "A1", {1}, "A2", {2},
  "A3", {3}, _, Range[3]];
timeout = If[Environment["MTR_VERIFY_TIMEOUT"] === $Failed, 120,
  ToExpression[Environment["MTR_VERIFY_TIMEOUT"]]];
Do[
  ex = SelectFirst[ref, #["name"] == "A" <> ToString[j] &];
  n = ex["particles"];
  If[n =!= currentN,
    LoadRuleCatalog[FileNameJoin[{dir, "NativeRules_n" <> ToString[n] <> ".json"}],
      UsePreparedData -> False];
    currentN = n];
  input = MassiveTensorReduction`Private`rowExpression[
    MassiveTensorReduction`Private`readRow[ex["input"], n]];
  expected = MassiveTensorReduction`Private`rowExpression[
    MassiveTensorReduction`Private`readRow[ex["output"], n]] /
    MassiveTensorReduction`Private`massPolynomial[ex["denominator"], n];
  result = TimeConstrained[
    AmplitudeReduce[input, UsePreparedData -> False,
      AutoSavePreparedData -> False, ReductionTrace -> True], timeout, $Aborted];
  If[result === $Aborted, Print[{ex["name"], "PreparationTimedOut"}]; Exit[2]];
  report = $LastAmplitudeReduction;
  same = TrueQ[report["Completed"]] && TrueQ[Expand[result - expected] === 0];
  Print[{ex["name"], "ExactOutput" -> same,
    "AmplitudeApplications" -> report["AmplitudeApplications"],
    "PreparationApplications" -> report["PreparationApplications"],
    "DisplayedSteps" -> report["DisplayedSteps"]}];
  If[j == 1,
    view = ReductionSteps[report];
    stepData = MassiveTensorReduction`Private`traceViewData[report];
    firstFrame = MassiveTensorReduction`Private`traceFrame[stepData, 0];
    lastFrame = MassiveTensorReduction`Private`traceFrame[stepData,
      report["DisplayedSteps"]];
    displayReady = !FailureQ[view] && Head[firstFrame] === Column &&
      Head[lastFrame] === Column;
    Print[{"A1", "StepDisplayReady" -> displayReady}];
    passed = passed && displayReady];
  passed = passed && same,
  {j, cases}];
If[passed, Print["All cold reductions agree with the reference."]; Exit[0], Exit[1]];
