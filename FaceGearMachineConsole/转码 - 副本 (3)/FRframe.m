(* ::Package:: *)

BeginPackage["FRframe`"]
FRframe::usage="FRframe[r1_,t_]\:6c42Frenet\:6807\:67b6"
Needs["Cross4d`","E:\\mathematica\\Cross4d`"]
Begin["`private`"]
FRframe[r1_,t_]:=Module[{x,y,z,temp1,temp2,temp3,N1,k1},{temp1,temp2}=Table[FullSimplify[D[r1[t],{t,i}]],{i,1,2,1}];N1[k_]:=Sqrt[k.k];x=temp1/N1[temp1];k1=Cross4d[temp1,temp2];z=k1/N1[k1];y=Cross4d[z,x];Return[{x,y,z}]]
End[]
(*Protect[FRframe]*)
EndPackage[]












