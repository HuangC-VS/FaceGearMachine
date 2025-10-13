(* ::Package:: *)

BeginPackage["CRtransform`"]
CRtransform::usage="CRtransform[xy_,theta_,c_,d_,e_]\:9f50\:6b21\:5750\:6807\:53d8\:6362\:77e9\:9635,\:4ece\:8001\:5750\:6807\:5230\:65b0\:5750\:6807\:9006\:65f6\:9488\:65cb\:8f6c\:4e3a\:6b63\:ff0cc\:ff0cd\:ff0ce\:4e3a\:8001\:5750\:6807\:539f\:70b9\:5728\:65b0\:5750\:6807\:4e2d\:7684\:8868\:793a"
Begin["`private`"]
CRtransform[a_,b_,c_,d_,e_]:=Module[{A},A=Table[0,{i,1,4,1},{j,1,4,1}];Do[A[[i,i]]=1,{i,1,4,1}];Switch[ToString[a],"xy",A[[1,1]]=Cos[b];A[[2,2]]=Cos[b];A[[1,2]]=Sin[b];A[[2,1]]=-Sin[b];,"yz",A[[2,2]]=Cos[b];A[[3,3]]=Cos[b];A[[2,3]]=Sin[b];A[[3,2]]=-Sin[b];,"zx",A[[1,1]]=Cos[b];A[[3,3]]=Cos[b];A[[3,1]]=Sin[b];A[[1,3]]=-Sin[b];];A[[1,4]]=c;A[[2,4]]=d;A[[3,4]]=e;Return[A]]
End[]
(*Protect[CRtransform]*)
EndPackage[]




