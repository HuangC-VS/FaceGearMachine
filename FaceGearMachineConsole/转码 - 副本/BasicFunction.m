(* ::Package:: *)

BeginPackage["BasicFunction`"]
GenValueList::usage="GenValueList[StartValue_,EndValue_,ValueNum_]\:751f\:6210\:77e2\:91cf\:5217\:8868"
Begin["`private`"]
GenValueList[StartValue_,EndValue_,ValueNum_]:=Module[{},Range[StartValue,EndValue,(EndValue-StartValue)/(ValueNum-1)]];
End[]
EndPackage[]

BeginPackage["BasicFunction`"]
GenCurveByFunction::usage="GenCurveByFunction[ValuePara_,PoinCurvefFun_]\:751f\:6210\:70b9\:4e91\:5217\:8868"
Begin["`private`"]
GenCurveByFunction[ValuePara_,PoinCurvefFun_]:=Module[{ValueList,vValueList},ValueList=GenValueList[ValuePara[[1]],ValuePara[[2]],ValuePara[[3]]];
Table[PoinCurvefFun[ValueList[[i]]][[1;;3]],{i,Length[ValueList]}]];
End[]
EndPackage[]

BeginPackage["BasicFunction`"]
GenGridSurfByFunction::usage="GenGridSurfByFunction[uValuePara_,vValuePara_,PoinSurfFun_]\:751f\:6210\:70b9\:4e91\:5217\:8868"
Begin["`private`"]
GenGridSurfByFunction[uValuePara_,vValuePara_,PoinSurfFun_]:=Module[{uValueList,vValueList},uValueList=GenValueList[uValuePara[[1]],uValuePara[[2]],uValuePara[[3]]];
vValueList=GenValueList[vValuePara[[1]],vValuePara[[2]],vValuePara[[3]]];
Table[PoinSurfFun[uValueList[[i]],vValueList[[j]]][[1;;3]],{i,Length[uValueList]},{j,Length[vValueList]}]];
End[]
EndPackage[]

BeginPackage["BasicFunction`"]
NormalizeRealVector::usage="NormalizeRealVector[InVector]\:5355\:4f4d\:5316\:5b9e\:77e2\:91cf"
Begin["`private`"]
NormalizeRealVector[InVector_]:=InVector/Sqrt[InVector.InVector];
End[]
EndPackage[]






