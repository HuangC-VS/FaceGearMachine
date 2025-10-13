(* ::Package:: *)

BeginPackage["Revel`"]
Revel::usage="Revel[w1_,w2_,m01_,r1_,e_,v1_,v2_]\:6c42\:76f8\:5bf9\:901f\:5ea6"
Begin["`private`"]
Needs["Cross4d`","E:\\mathematica\\Cross4d`"]
Revel[w1_,w2_,m01_,r1_,e_,v1_,v2_]:=Module[{A},A=Cross4d[w1,m01.r1]-Cross4d[w2,m01.r1]-Cross4d[w2,e]+v1-v2;Return[A]]
End[]
(*Protect[Revel]*)
EndPackage[]




