(* ::Package:: *)

(*
  Local two-body Fokker--Planck coefficients derived in three stages:

    1. zY = (E, Y, x),  Y = L^2,  x = Lz/L;
    2. zR = (E, R, x),  R = Y/Lc2(E), as a consistency check;
    3. (R, x; E), with E held fixed, followed by R -> 0.

  Stage 1 exposes the exact block-diagonal diffusion structure without
  introducing derivatives of Lc2(E).  Stage 2 retains those derivatives
  internally and checks the (E,R,x) expressions.  Stage 3 treats Lc2(E)
  as constant because E is a parameter; its small-R limit gives the
  fixed-energy coefficients used by the transport equation.

  Assumptions:
    * spherical, locally isotropic field-star distribution;
    * Phi and r are fixed during a local velocity kick;
    * <Delta v_perpendicular^2> is the sum over both perpendicular axes;
    * v > 0, L > 0, and Lc2(E) > 0.

  Run from the repository root with, for example,

    WolframKernel -noinit -noprompt \
      -run 'Get["derivations/derive_two_body_3d_block.wl"]; Quit[]'
*)

Begin["TwoBodyFP3D`"];
ClearAll["TwoBodyFP3D`*"];

(* ----------------------------------------------------------------- *)
(* 1. Base spherical velocity coordinates and local moments.         *)
(* ----------------------------------------------------------------- *)

base = {v, mu, phi};

metric = DiagonalMatrix[{
   1,
   v^2/(1 - mu^2),
   v^2 (1 - mu^2)
}];
inverseMetric = Simplify[Inverse[metric]];

christoffel = Simplify@Table[
   1/2 Sum[
     inverseMetric[[k, m]] (
       D[metric[[m, i]], base[[j]]] +
       D[metric[[m, j]], base[[i]]] -
       D[metric[[i, j]], base[[m]]]
     ),
     {m, 1, 3}
   ],
   {k, 1, 3}, {i, 1, 3}, {j, 1, 3}
];

baseDrift = {dvParallel, 0, 0};
baseDiffusion = DiagonalMatrix[{
   dvParallel2,
   (1 - mu^2) dvPerpendicular2/(2 v^2),
   dvPerpendicular2/(2 v^2 (1 - mu^2))
}];

energy = v^2/2 + potential;
ellSquared = r^2 v^2 (1 - mu^2);
inclination = Sin[thetaR] Sin[phi];

itoTransform[coordinates_] := Module[
  {jacobian, covariantHessian, drift, diffusion},
  jacobian = D[coordinates, {base}];
  covariantHessian[lambda_, i_, j_] :=
    D[coordinates[[lambda]], base[[i]], base[[j]]] -
    Sum[
      christoffel[[k, i, j]]
        D[coordinates[[lambda]], base[[k]]],
      {k, 1, 3}
    ];
  drift = FullSimplify@Table[
    Sum[jacobian[[lambda, i]] baseDrift[[i]], {i, 1, 3}] +
    1/2 Sum[
      covariantHessian[lambda, i, j] baseDiffusion[[i, j]],
      {i, 1, 3}, {j, 1, 3}
    ],
    {lambda, Length[coordinates]}
  ];
  diffusion = FullSimplify[
    jacobian . baseDiffusion . Transpose[jacobian]
  ];
  {drift, diffusion}
];

baseAssumptions =
  Element[
    {v, mu, phi, thetaR, r, potential,
     dvParallel, dvParallel2, dvPerpendicular2},
    Reals
  ] &&
  v > 0 && r > 0 && -1 < mu < 1 &&
  dvParallel2 >= 0 && dvPerpendicular2 >= 0 &&
  lc2[energy] > 0;

(* ----------------------------------------------------------------- *)
(* 2. Primary derivation in (E,Y,x), where Y=L^2.                    *)
(* ----------------------------------------------------------------- *)

targetEYx = {energy, ellSquared, inclination};
{mechanicalDriftEYx, mechanicalDiffusionEYx} =
  itoTransform[targetEYx];

(* E is Euler's number in the Wolfram Language, so eVar, yVar, and
   xVar denote the displayed coordinates E, Y, and x. *)
vSquared = 2 (eVar - potential);

driftE =
  Sqrt[vSquared] dvParallel +
  (dvParallel2 + dvPerpendicular2)/2;
driftY =
  2 yVar dvParallel/Sqrt[vSquared] +
  yVar dvParallel2/vSquared +
  r^2 dvPerpendicular2 -
  yVar dvPerpendicular2/(2 vSquared);
driftXFromY =
  -r^2 dvPerpendicular2 xVar/(4 yVar);

diffusionEE = vSquared dvParallel2;
diffusionEY = 2 yVar dvParallel2;
diffusionYY =
  4 yVar^2 dvParallel2/vSquared +
  2 r^2 yVar dvPerpendicular2 -
  2 yVar^2 dvPerpendicular2/vSquared;
diffusionXXFromY =
  r^2*dvPerpendicular2*
    (Sin[thetaR]^2 - xVar^2)/(2*yVar);

readableDriftEYx = {driftE, driftY, driftXFromY};
readableDiffusionEYx = {
  {diffusionEE, diffusionEY, 0},
  {diffusionEY, diffusionYY, 0},
  {0, 0, diffusionXXFromY}
};

toBaseEYx = {
  eVar -> energy,
  yVar -> ellSquared,
  xVar -> inclination
};

driftResidualEYx = FullSimplify[
  mechanicalDriftEYx - (readableDriftEYx /. toBaseEYx),
  baseAssumptions
];
diffusionResidualEYx = FullSimplify[
  mechanicalDiffusionEYx -
    (readableDiffusionEYx /. toBaseEYx),
  baseAssumptions
];

driftEYxVerified =
  TrueQ[driftResidualEYx === ConstantArray[0, 3]];
diffusionEYxVerified =
  TrueQ[diffusionResidualEYx === ConstantArray[0, {3, 3}]];
energyXVerified = TrueQ[
  FullSimplify[mechanicalDiffusionEYx[[1, 3]] == 0,
    baseAssumptions]
];
ellSquaredXVerified = TrueQ[
  FullSimplify[mechanicalDiffusionEYx[[2, 3]] == 0,
    baseAssumptions]
];
blockDiagonalVerified =
  energyXVerified && ellSquaredXVerified;

(* ----------------------------------------------------------------- *)
(* 3. Secondary transformation to (E,R,x), R=Y/Lc2(E).              *)
(* ----------------------------------------------------------------- *)

g = lc2[eVar];
g1 = Derivative[1][lc2][eVar];
g2 = Derivative[2][lc2][eVar];
h = g1/g;

(* Apply the multivariate Itô rule to R(E,Y)=Y/g. *)
rFromEY = yVar/g;
rE = D[rFromEY, eVar];
rY = D[rFromEY, yVar];
rEE = D[rFromEY, {eVar, 2}];
rEY = D[rFromEY, eVar, yVar];

secondaryDriftR = FullSimplify[
  rE driftE + rY driftY +
  1/2 (rEE diffusionEE + 2 rEY diffusionEY)
];
secondaryDiffusionER = FullSimplify[
  rE diffusionEE + rY diffusionEY
];
secondaryDiffusionRR = FullSimplify[
  rE^2 diffusionEE +
  2 rE rY diffusionEY +
  rY^2 diffusionYY
];

toRRules = {yVar -> g rVar};

driftR = (
  2 rVar dvParallel/Sqrt[vSquared] +
  rVar dvParallel2/vSquared +
  r^2 dvPerpendicular2/g -
  rVar dvPerpendicular2/(2 vSquared) -
  rVar h driftE +
  (rVar/2) (2 h^2 - g2/g) vSquared dvParallel2 -
  2 rVar h dvParallel2
);
driftXFromR =
  -r^2 dvPerpendicular2 xVar/(4 g rVar);

diffusionER =
  rVar (2 - h vSquared) dvParallel2;
diffusionRR = (
  rVar^2 (2/Sqrt[vSquared] - h Sqrt[vSquared])^2
    dvParallel2 +
  2 r^2 rVar dvPerpendicular2/g -
  2 rVar^2 dvPerpendicular2/vSquared
);
diffusionXXFromR =
  r^2*dvPerpendicular2*
    (Sin[thetaR]^2 - xVar^2)/(2*g*rVar);

readableDriftERx = {driftE, driftR, driftXFromR};
readableDiffusionERx = {
  {diffusionEE, diffusionER, 0},
  {diffusionER, diffusionRR, 0},
  {0, 0, diffusionXXFromR}
};

secondaryResidual = FullSimplify[{
  (secondaryDriftR /. toRRules) - driftR,
  (secondaryDiffusionER /. toRRules) - diffusionER,
  (secondaryDiffusionRR /. toRRules) - diffusionRR
}];
secondaryTransformVerified =
  TrueQ[secondaryResidual === ConstantArray[0, 3]];

(* Independently transform directly from (v,mu,phi) to (E,R,x). *)
targetERx = {
  energy,
  ellSquared/lc2[energy],
  inclination
};
{mechanicalDriftERx, mechanicalDiffusionERx} =
  itoTransform[targetERx];

toBaseERx = {
  eVar -> energy,
  rVar -> ellSquared/lc2[energy],
  xVar -> inclination
};
driftResidualERx = FullSimplify[
  mechanicalDriftERx - (readableDriftERx /. toBaseERx),
  baseAssumptions
];
diffusionResidualERx = FullSimplify[
  mechanicalDiffusionERx -
    (readableDiffusionERx /. toBaseERx),
  baseAssumptions
];
driftERxVerified =
  TrueQ[driftResidualERx === ConstantArray[0, 3]];
diffusionERxVerified =
  TrueQ[diffusionResidualERx === ConstantArray[0, {3, 3}]];

(* ----------------------------------------------------------------- *)
(* 4. Hold E fixed: (R,x;E), then take the eccentric-orbit limit.    *)
(* ----------------------------------------------------------------- *)

(* With E fixed, g=Lc2(E) is a constant in Y -> R=Y/g. *)
fixedEDriftR = FullSimplify[(driftY/g) /. toRRules];
fixedEDriftX = driftXFromR;
fixedEDiffusionRR =
  FullSimplify[(diffusionYY/g^2) /. toRRules];
fixedEDiffusionRX = 0;
fixedEDiffusionXX = diffusionXXFromR;

fixedEDriftLeading = FullSimplify[
  Limit[fixedEDriftR, rVar -> 0],
  g > 0
];
fixedEDiffusionLeading = FullSimplify[
  Limit[fixedEDiffusionRR/rVar, rVar -> 0],
  g > 0
];

appendix2DriftR = r^2 dvPerpendicular2/g;
appendix2DiffusionRRSlope = 2 r^2 dvPerpendicular2/g;

appendix2RDriftVerified =
  TrueQ[FullSimplify[
    fixedEDriftLeading == appendix2DriftR, g > 0]];
appendix2RRVerified =
  TrueQ[FullSimplify[
    fixedEDiffusionLeading == appendix2DiffusionRRSlope,
    g > 0]];
appendix2XVerified = TrueQ[
  fixedEDriftX ===
    -r^2 dvPerpendicular2 xVar/(4 g rVar) &&
  fixedEDiffusionXX ===
    r^2*dvPerpendicular2*
      (Sin[thetaR]^2 - xVar^2)/(2*g*rVar) &&
  fixedEDiffusionRX === 0
];
appendix2Verified =
  appendix2RDriftVerified &&
  appendix2RRVerified &&
  appendix2XVerified;

allChecksPassed = And[
  driftEYxVerified,
  diffusionEYxVerified,
  blockDiagonalVerified,
  secondaryTransformVerified,
  driftERxVerified,
  diffusionERxVerified,
  appendix2Verified
];

(* ----------------------------------------------------------------- *)
(* 5. Readable output.                                               *)
(* ----------------------------------------------------------------- *)

Print["============================================================"];
Print["PRIMARY LOCAL COEFFICIENTS IN z = (E, Y=L^2, x)"];
Print["============================================================"];
Print["Drift vector A^a = <Delta z^a> / Delta t:"];
Print[TraditionalForm[Column[{
  HoldForm[aE] == readableDriftEYx[[1]],
  HoldForm[aY] == readableDriftEYx[[2]],
  HoldForm[aX] == readableDriftEYx[[3]]
}]]];
Print["\nDiffusion matrix D^{ab} = <Delta z^a Delta z^b> / Delta t:"];
Print[TraditionalForm[MatrixForm[readableDiffusionEYx]]];
Print["D^(E x) = 0: ", energyXVerified];
Print["D^(Y x) = 0: ", ellSquaredXVerified];
Print["Exact (E,Y) + x block diagonal form: ",
  blockDiagonalVerified];
Print["Mechanical (E,Y,x) drift check: ", driftEYxVerified];
Print["Mechanical (E,Y,x) diffusion check: ",
  diffusionEYxVerified];

Print["\n============================================================"];
Print["INTERNAL CONSISTENCY CHECK IN z = (E, R, x)"];
Print["============================================================"];
Print["Secondary Y -> R Itô transformation: ",
  secondaryTransformVerified];
Print["Direct mechanical drift check: ", driftERxVerified];
Print["Direct mechanical diffusion check: ", diffusionERxVerified];

Print["\n============================================================"];
Print["FIXED-ENERGY COEFFICIENTS IN (R, x; E)"];
Print["============================================================"];
Print[TraditionalForm[Column[{
  HoldForm[aRFixedE] == fixedEDriftR,
  HoldForm[aXFixedE] == fixedEDriftX,
  HoldForm[dRRFixedE] == fixedEDiffusionRR,
  HoldForm[dRXFixedE] == fixedEDiffusionRX,
  HoldForm[dXXFixedE] == fixedEDiffusionXX
}]]];
Print["\nSmall-R coefficients:"];
Print[TraditionalForm[Column[{
  HoldForm[Limit[aRFixedE, rVar -> 0]] ==
    fixedEDriftLeading,
  HoldForm[Limit[dRRFixedE/rVar, rVar -> 0]] ==
    fixedEDiffusionLeading
}]]];
Print["Agreement with appendix2.tex: ", appendix2Verified];
Print["\nALL CHECKS PASSED: ", allChecksPassed];

If[! allChecksPassed,
  Print["\nWARNING: at least one symbolic verification failed."];
  Print["(E,Y,x) drift residual: ",
    InputForm[driftResidualEYx]];
  Print["(E,Y,x) diffusion residual: ",
    InputForm[diffusionResidualEYx]];
  Print["Secondary-transform residual: ",
    InputForm[secondaryResidual]];
  Print["(E,R,x) drift residual: ",
    InputForm[driftResidualERx]];
  Print["(E,R,x) diffusion residual: ",
    InputForm[diffusionResidualERx]];
];

End[];
