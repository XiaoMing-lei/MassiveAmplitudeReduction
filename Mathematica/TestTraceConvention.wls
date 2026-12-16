(* Run in a fresh kernel: wolframscript -file TestTraceConvention.wls *)
traceTestDir = DirectoryName[$InputFileName];
Block[{MassiveTensorReduction`$LoadPreparedTable = False},
  Get[FileNameJoin[{traceTestDir, "MassiveTensorReduction.m"}]]];

twoTrace = TensorTrace[{1, 2}];
traceBoxes = ToBoxes[AmplitudeForm[TensorTrace[{1, 2}]], StandardForm];
visibleTraceBoxes = FixedPoint[# /. InterpretationBox[b_, ___] :> b &,
  traceBoxes];

traceChecks = <|
  "TwoTraceUsesPositivePhysicalSign" ->
    SameQ[twoTrace, -MassiveTensorReduction`Private`normalizeUnit[
      1, {1, 2}, {1, 0}]],
  "DiagonalTrace" -> SameQ[TensorTrace[{1, 1}], 2 m[1]^2],
  "CyclicFourTrace" -> SameQ[TensorTrace[{2, 3, 4, 1}],
    TensorTrace[{1, 2, 3, 4}, 0]],
  "FourTraceUsesPhysicalSign" -> SameQ[TensorTrace[{1, 2, 3, 4}, 0],
    -MassiveTensorReduction`Private`normalizeUnit[1, {1, 2, 3, 4},
      {0, 1, 0, 1}]],
  "ScalarProductCompatibility" -> SameQ[ScalarProduct[1, 2], twoTrace],
  "DisplayUsesTrace" -> !FreeQ[visibleTraceBoxes, "tr"],
  "DisplayHasNoScalarS" -> FreeQ[visibleTraceBoxes, SubscriptBox["s", _]]
|>;
Print[traceChecks];
Exit[If[And @@ Values[traceChecks], 0, 1]];
