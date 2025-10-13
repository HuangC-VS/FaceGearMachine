(* ::Package:: *)

BeginPackage["CRtransformV`"]
CRtransformV::usage="CRtransformV[ToCoordinate,FromCoordinate]\:9f50\:6b21\:5750\:6807\:53d8\:6362\:77e9\:9635"
Begin["`private`"]
CRtransformV[ToCoordinate_,FromCoordinate_]:=
Module[{Cm,Cn,temp},Cm=ToCoordinate;Cn=FromCoordinate;temp=IdentityMatrix[4](*Table[0,{i,4},{j,4}]*);
Do[temp[[i,j]]=Cm[[i]].Cn[[j]],{i,3},{j,3}];
(*Do[temp[[i,4]]=Cn[[4,1;;3]].Cm[[i,1;;3]],{i,3}];*)
Do[temp[[i,4]]=Cn[[4,i]],{i,3}];
Return[temp]]
End[]
EndPackage[]




