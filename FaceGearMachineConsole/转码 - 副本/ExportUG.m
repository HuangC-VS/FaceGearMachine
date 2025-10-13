(* ::Package:: *)

BeginPackage["ExportUG`"]
ExportUGCurve::usage="ExportUGCurve[ExportPath_,InData_]\:5bfc\:51faUG\:6570\:636e\:6587\:4ef6"
Begin["`private`"]
ExportUGCurve[ExportPath_,InData_]:=Module[{},Export[ExportPath,InData]];
End[]
EndPackage[]
BeginPackage["ExportUG`"]
ExportUGSurf3D::usage="ExportUGSurf3D[ExportPath,InData]\:5bfc\:51faUG\:6570\:636e\:6587\:4ef6"
Begin["`private`"]
ExportUGSurf3D[ExportPath_,InData_]:=Module[{FstDimPointNum,SecDimPointNum,TotalPointNum,SignVec,TempTable},
FstDimPointNum=Length[InData];SecDimPointNum=Length[InData[[1]]];
SignVec=Table[{"ROW "<>ToString[i]},{i,Length[InData]}];
TempTable=Riffle[N[InData],SignVec,{1,-1,2}];
Export[ExportPath,Flatten[TempTable,1],"TSV","TextDelimiters"->None]];
End[]
EndPackage[]





