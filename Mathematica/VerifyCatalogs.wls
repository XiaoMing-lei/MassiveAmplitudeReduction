(* Verify source hashes, every parent row and its ordered projection.
   Run from a fresh kernel with wolframscript -file Mathematica/VerifyCatalogs.wls. *)
allQueries = MemberQ[$ScriptCommandLine,"--all"];
dir = DirectoryName[$InputFileName];
Block[{MassiveTensorReduction`$LoadPreparedTable = False},
  Get[FileNameJoin[{dir, "MassiveTensorReduction.m"}]]];
verify[condition_, message_] := If[!TrueQ[condition], Print[{"Failed",message}]; Exit[1]];
Do[
  name = {"n3_d6","n4_d8","n5_d10","n6_indexed"}[[n-2]];
  file = FileNameJoin[{dir,"NativeRules_n"<>ToString[n]<>".json"}];
  src = FileNameJoin[{DirectoryName[dir],"Catalogs",name<>".json"}];
  data = Import[file,"RawJSON"];
  verify[data["source_sha256"] === IntegerString[FileHash[src,"SHA256"],16,64],{n,"catalog digest"}];
  original = Select[Import[src,"RawJSON"]["parents"],TrueQ[#["active"]]&];
  {loadSeconds,status} = AbsoluteTiming[LoadRuleCatalog[file,UsePreparedData->False]];
  verify[AssociationQ[status] && status["Particles"]===n &&
    status["Rules"]===Length[original] && status["Rules"]==={23,61,135,255}[[n-2]] &&
    status["PreparedDataLoaded"]===False,{n,"load",status}];
  all = MassiveTensorReduction`Private`$nativeParents;
  verify[Lookup[all,"id"] === Lookup[original,"id"],{n,"active IDs"}];
  Do[
    ref = original[[k]]["row"] /. {powers:{__Integer},a_Integer} /; Length[powers]>n :> {Take[powers,n],a};
    verify[MassiveTensorReduction`Private`sameRows[all[[k]]["Row"],
      MassiveTensorReduction`Private`readRow[ref,n]],{n,all[[k]]["id"],"coefficients"}],
    {k,Length[all]}];
  generated = Select[all,!TrueQ[#["original"]]&];
  verify[Length[generated]==={2,7,20,39}[[n-2]],{n,"generated count"}];
  queryTimes = {};
  Do[
    pat = First[parent["Patterns"]]; graph = pat["Graph"];
    ids = Range[Length[graph[[1]]]];
    raw = MassiveTensorReduction`Private`nativeEmbed[parent,pat,graph,
      Range[Length[graph[[2]]]],AssociationThread[ids,ids]];
    verify[MassiveTensorReduction`Private`sameRows[parent["Row"],raw],{n,parent["id"],"projection"}];
    If[!allQueries && parent=!=First[generated],Continue[]];
    mon = parent["Head"];
    input = Times @@ (Apply[TensorUnit,#]& /@ mon);
    pivot = parent["Row"][MassiveTensorReduction`Private`monKey[mon]][[2]];
    expected = input - MassiveTensorReduction`Private`rowExpression[parent["Row"]]/pivot;
    {elapsed,answer} = AbsoluteTiming[TimeConstrained[AmplitudeReduce[input,UsePreparedData->False,
      AutoSavePreparedData->False,ReductionTrace->True],90,$Aborted]];
    AppendTo[queryTimes,elapsed];
    verify[TrueQ[$LastAmplitudeReduction["Completed"]] && $LastAmplitudeReduction["AmplitudeApplications"]>0 &&
      Expand[answer-expected]===0,{n,parent["id"],"generated replacement"}];
    If[parent===First[generated],verify[!FailureQ[ReductionSteps[$LastAmplitudeReduction]],{n,"display"}]],
    {parent,generated}];
  If[MemberQ[{4,5},n],
    (* One context with an extra bracket and one with two slots contracted. *)
    witness = If[n==4,55,134];
    parent = SelectFirst[generated,#["id"]===witness&];
    pat = First[parent["Patterns"]]; graph = pat["Graph"];
    {ll,bb,ee}=graph;
    ids=Range[Length[ll]];
    If[n==4,
      attached = Length[ll]+1;
      context = {Join[ll,{1,3}],Append[bb,{attached,attached+1,0}],
                 Append[ee,{pat["Ports"][[2]],attached}]},
      context = {ll,bb,Append[ee,{2,7}]}];
    observed = MassiveTensorReduction`Private`nativeEmbed[parent,pat,context,
        Range[Length[bb]],AssociationThread[ids,ids]];
    wanted = MassiveTensorReduction`Private`readRow[If[n==4,
        {{{{1,0,{1,2},{0}},{2,0,{3,1,4},{0,1}}},{{{0,1,0,0},-1}}},{{{1,0,{1,4},{1}},{2,0,{2,1,3},{1,0}}},{{{1,0,0,0},1}}},{{{2,0,{1,3,4},{0,1}},{2,0,{2,1,3},{1,0}}},{{{0,0,0,0},-1}}},{{{1,0,{1,4},{0}},{2,0,{2,1,3},{1,0}}},{{{0,0,0,1},1}}},{{{1,0,{1,3},{0}},{1,0,{2,4},{1}}},{{{2,0,0,0},1}}},{{{1,0,{2,4},{1}},{3,0,{1,3,1,3},{0,1,0}}},{{{0,0,0,0},1}}},{{{1,0,{2,4},{1}},{3,0,{1,4,1,3},{0,1,0}}},{{{0,0,0,0},1}}}},{{{{1,0,{1,3},{1}},{1,0,{2,5},{1}},{2,0,{1,2,4},{1,0}}},{{{1,0,0,0,0},-1}}},{{{1,0,{1,3},{1}},{1,0,{2,5},{1}},{2,0,{1,2,4},{0,1}}},{{{0,0,0,1,0},1}}},{{{1,0,{1,3},{1}},{1,0,{2,5},{1}},{3,0,{1,2,5,4},{0,1,0}}},{{{0,0,0,0,0},-1}}},{{{1,0,{1,4},{0}},{1,0,{2,5},{1}},{2,0,{1,2,3},{0,1}}},{{{1,0,0,0,0},1}}},{{{1,0,{2,5},{1}},{2,0,{1,2,3},{0,1}},{2,0,{1,3,4},{1,0}}},{{{0,0,0,0,0},-1}}},{{{1,0,{1,3},{0}},{1,0,{2,5},{1}},{2,0,{1,2,4},{1,0}}},{{{0,0,1,0,0},-1}}},{{{1,0,{1,4},{0}},{1,0,{2,3},{1}},{3,0,{1,2,4,5},{1,0,1}}},{{{0,0,0,0,0},1}}},{{{1,0,{1,4},{0}},{1,0,{3,5},{1}},{3,0,{1,2,4,2},{1,0,1}}},{{{0,0,0,0,0},1}}},{{{1,0,{1,4},{0}},{1,0,{3,5},{1}},{3,0,{1,2,5,2},{1,0,1}}},{{{0,0,0,0,0},1}}},{{{1,0,{1,4},{0}},{1,0,{2,3},{1}},{2,0,{1,2,5},{1,0}}},{{{0,0,0,0,1},-1}}}}],n];
    verify[MassiveTensorReduction`Private`sameRows[observed,
           MassiveTensorReduction`Private`scaleRow[wanted,1/parent["denominator"]]],{n,witness,"fixed-slot contraction"}]];
  Print[{"Particles"->n,"Parents"->Length[all],"OrderedIdentities"->Length[generated],"Reductions"->Length[queryTimes],
     "LoadSeconds"->loadSeconds,"FirstQuerySeconds"->First[queryTimes],
     "TotalQuerySeconds"->Total[queryTimes]}],
  {n,3,6}];
Print["All catalog checks passed."];
Exit[0];
