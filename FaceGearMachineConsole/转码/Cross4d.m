(* ::Package:: *)

BeginPackage["Cross4d`"]
Cross4d::usage="Cross4d[r1_,r2_]\:9f50\:6b21\:5750\:6807\:7684\:53c9\:79ef"
Begin["`private`"]
Cross4d[r1_,r2_]:=Module[{A,B},A=Table[0,{i,1,Length[r2],1},{j,1,Length[r2],1}];A[[1,2]]=-r1[[3]];A[[1,3]]=r1[[2]];A[[2,3]]=-r1[[1]];A[[2,1]]=r1 [[3]];A[[3,1]]=-r1[[2]];A[[3,2]]=r1[[1]];
B=A.r2;Return[B]]
End[]
(*Protect[Cross4d]*)
EndPackage[]












