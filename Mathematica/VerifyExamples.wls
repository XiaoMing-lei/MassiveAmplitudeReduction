dir = DirectoryName[$InputFileName];
notebook = Get[FileNameJoin[{dir,"AmplitudeReduceExamples.nb"}]];
cells = Cases[notebook, Cell[BoxData[b_],"Input",___] :> b, Infinity];
Do[
 boxes = cells[[i]] /. RowBox[{"NotebookDirectory","[","]"}] :> ToString[dir,InputForm];
 value = CheckAbort[TimeConstrained[ToExpression[boxes,StandardForm],180,$Aborted],$Aborted];
 If[value === $Aborted || FailureQ[value], Print["Failed cell ",i,": ",value]; Exit[1]];
 Print["Evaluated cell ",i];
 Null,
 {i,Length[cells]}];
If[Length[runs] =!= 3 || !AllTrue[runs,AssociationQ[#] && KeyExistsQ[#,"Expression"] && FreeQ[#["Expression"], _Failure|$Failed|$Aborted]&],Exit[2]];
Print[Map[KeyTake[#,{"Status","RuleApplications","AmplitudeApplications","PreparationApplications","Applications"}]&,runs]];

ref=Import[FileNameJoin[{DirectoryName[dir],"examples","reference.json"}],"RawJSON"];
Do[ex=SelectFirst[ref,#["name"]=="A"<>ToString[j]&]; n=ex["particles"];
 expected=MassiveTensorReduction`Private`rowExpression[MassiveTensorReduction`Private`readRow[ex["output"],n]]/MassiveTensorReduction`Private`massPolynomial[ex["denominator"],n];
 input=MassiveTensorReduction`Private`rowExpression[MassiveTensorReduction`Private`readRow[ex["input"],n]];
 If[Expand[input-inputs[[j]]]=!=0 || Expand[expected-runs[[j]]["Expression"]]=!=0 || !TrueQ[runs[[j]]["Completed"]], Print["Mismatch ",j];Exit[3]],{j,3}];
Print["All notebook inputs and exact outputs agree with the reference."];
Exit[0];