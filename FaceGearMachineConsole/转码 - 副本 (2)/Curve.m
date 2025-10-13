(* ::Package:: *)

BeginPackage["Curve`"]
Cycloid::usage="Cycloid[theta3_,R1_,m_,k1_,t_]\:6c42\:6807\:51c6\:6446\:7ebf\:65b9\:7a0b"
Begin["`private`"]
Cycloid[theta3_,R1_,m_,k1_,t_]:=Module[{x,y,z},x=R1*((1+m*Cos[theta3]*(1-k1*Cos[t]))*Cos[m*t]+m*k1*Sin[t]*Sin[m*t]);y=R1*((1+m*Cos[theta3]*(1-k1*Cos[t]))*Sin[m*t]-m*k1*Sin[t]*Cos[m*t]);z=m*k1*R1*Sin[theta3]*(1+Cos[t]);Return[{x,y,z,1}]]
End[]
EndPackage[]
BeginPackage["Curve`"]
NoInvolute::usage="NoInvolute[R1_,t_]\:666e\:901a\:6e10\:5f00\:7ebf\:65b9\:7a0b"
Begin["`private`"]
NoInvolute[R1_,t_]:=Module[{x,y,z},x=R1*(Cos[t]+t*Sin[t]);y=R1*(Sin[t]-t*Cos[t]);z=0;Return[{x,y,z,1}]]
End[]

EndPackage[]




