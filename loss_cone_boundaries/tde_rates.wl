BeginPackage["TDERate`"];

initializeTDERate::usage = "initializeTDERate[] initializes precomputed tensors and compiled kernels.";
setTDERateBaseDirectory::usage = "setTDERateBaseDirectory[dir] sets where dependency files (e.g., Cloc_kerr.wl) are searched.";
getCompiledMatrix::usage = "getCompiledMatrix[] returns the Compiled matrix used by the compiled kernel.";
getReducedMatrix::usage = "getReducedMatrix[] returns the reduced matrix used by the compiled kernel.";
sol::usage = "sol[spin, chi, L] returns real roots of R[r, chi, spin, L] == 0.";
chisolplus::usage = "chisolplus[spin, chi] returns the (r, L) solution with positive L satisfying R==0 and dRdr==0.";
chisolplusL::usage = "chisolplusL[spin, chi] returns the positive-L branch of chisolplus[spin, chi].";
getLtde::usage = "getLtde[spin, chi, L] computes the negative (stretching) tidal eigenvalue at the outer radial turning point and theta=Pi/2.";
Ltdesol::usage = "Ltdesol[spin, chi, tidal] solves getLtde[spin, chi, L] + tidal == 0 for L.";
getLtdeThetaMin::usage = "getLtdeThetaMin[spin, chi, L] computes the negative (stretching) tidal eigenvalue at the outer radial turning point using theta_min.";
LtdesolThetaMin::usage = "LtdesolThetaMin[spin, chi, tidal] solves getLtdeThetaMin[spin, chi, L] + tidal == 0 for L.";
getLtdeAvg::usage = "getLtdeAvg[spin, chi, L] computes the phase-averaged negative (stretching) tidal eigenvalue over the polar wedge.";
LtdesolAvg::usage = "LtdesolAvg[spin, chi, tidal] solves getLtdeAvg[spin, chi, L] + tidal == 0 for L.";

Begin["`Private`"];

initializeTDERate::nocloc = "Could not find dependency file: `1`.";
initializeTDERate::badvar = "Reduced matrix contains unexpected variables: `1`.";


$initialized = False;
$baseDirectory = None;
$packageDirectory = Replace[DirectoryName[$InputFileName], "" :> Directory[]];
$compiledMatrix = None;
$reducedMatrix = None;

setTDERateBaseDirectory[dir_String] := ($baseDirectory = dir);

(* Physical constants *)
gn = 6.67430*10^(-11);
cc = 299792458;
msolar = 1.988*10^30;
rsolar = 6.957*10^8;
mstar = msolar;
rstar = rsolar;

initializeTDERate[] := Module[
    {clocPath, cloc, normalizeByName, candidates, reduced, compiled, i0},
    If[$initialized, Return[True]];

    (* Constants and assumptions *)
    Delta = r^2 - 2*r + a^2;
    Sigma = r^2 + a^2*Cos[theta]^2;
    T = (r^2 + a^2) - chi*L*a;
    Vr = T^2 - Delta*(r^2 + (chi*L - a)^2 + L^2 - L^2*chi^2);
    Vtheta = L^2 - L^2*chi^2 + a^2*Cos[theta]^2 - (chi*L/Tan[theta])^2 - a^2*Cos[theta]^2;

    (* Define derivatives *)
    dsub = {
        dt -> (-a*(a*Sin[theta]^2 - chi*L) + (r^2 + a^2)*T/Delta)/Sigma,
        dr -> -Sqrt[Vr]/Sigma,
        dtheta -> Sqrt[Vtheta]/Sigma,
        dphi -> (-a + chi*L/Sin[theta]^2 + a*T/Delta)/Sigma
    };

    (* Simplify with assumptions *)
    assume = {0 < a, 0 < theta < Pi, ep > 0, a^2 - 2*r + r^2 > 0, -1 < chi < 1, Element[L, Reals]};
    dsub = FullSimplify[dsub, Assumptions -> assume];

    (* Load and process Cloc *)
    candidates = DeleteDuplicates @ {
        If[StringQ[$baseDirectory], FileNameJoin[{$baseDirectory, "Cloc_kerr.wl"}], Nothing],
        FileNameJoin[{$packageDirectory, "Cloc_kerr.wl"}],
        FileNameJoin[{Directory[], "Cloc_kerr.wl"}]
    };
    clocPath = SelectFirst[candidates, FileExistsQ, Missing["NotFound"]];
    If[clocPath === Missing["NotFound"],
        Message[initializeTDERate::nocloc, StringRiffle[candidates, ", "]];
        Return[$Failed]
    ];

    normalizeByName = Dispatch @ {
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "dt"] :> dt,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "dr"] :> dr,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "dtheta"] :> dtheta,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "dphi"] :> dphi,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "r"] :> r,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "theta"] :> theta,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "a"] :> a,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "chi"] :> chi,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "L"] :> L,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "M"] :> M,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "e"] :> e,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "ep"] :> ep,
        HoldPattern[s_Symbol /; SymbolName[Unevaluated[s]] == "Q"] :> Q
    };

    cloc = Get[clocPath];
    cloc = cloc /. normalizeByName;
    cloc = cloc /. {M -> 1, e -> 0, ep -> 1, Q -> 0};
    reduced = cloc //. dsub;
    For[i0 = 1, i0 <= 4, i0++,
        (*reduced[[1,i0]]=Simplify[reduced[[1,i0]],Assumptions->assume];
        reduced[[i0,1]]=Simplify[reduced[[i0,1]],Assumptions->assume];*)
        reduced[[1, i0]] = 0;
        reduced[[i0, 1]] = 0;
        ];

    (* Define compiled function; map symbolic L -> compiled argument l *)
    compiled = Compile[
        {{a, _Real}, {chi, _Real}, {l, _Real}, {r, _Real}, {theta, _Real}},
        Evaluate[reduced /. L -> l],
        RuntimeOptions -> {"EvaluateSymbolically" -> False}
    ];
    $compiledMatrix = compiled;
    $reducedMatrix = reduced;

    (* Orbital mechanics *)
    R[r_, chi_, a_, L_] = Simplify[
        T^2 - (r^2 - 2*r + a^2)*(r^2 + (L*chi - a)^2 + L^2 - L^2*chi^2),
        Assumptions -> assume
    ];
    dRdr[r_, chi_, a_, L_] = D[R[r, chi, a, L], r];

    $initialized = True;
    True
];

getCompiledMatrix[] := Module[{},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    $compiledMatrix
];

getReducedMatrix[] := Module[{},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    $reducedMatrix
];

outerTurningRadius::noroot =
  "No real radial turning point was found for spin=`1`, x=`2`, L=`3`.";
stretchingEigenvalue::nostretch =
  "The local tidal tensor has no negative real eigenvalue: `1`.";

outerTurningRadius[spin_?NumericQ, chi_?NumericQ, ell_?NumericQ] :=
  Module[{roots},
    roots = sol[spin, chi, ell];
    If[!ListQ[roots] || roots === {} || !AllTrue[roots, NumericQ],
      Message[outerTurningRadius::noroot, spin, chi, ell];
      Return[$Failed]
    ];
    Max[roots]
  ];

(* The stretching eigenvalue is the unique negative spatial eigenvalue.
   Select it by sign rather than relying on Eigenvalues ordering. *)
stretchingEigenvalue[matrix_?MatrixQ] := Module[{values, value},
    values = Chop[Re[N[Eigenvalues[matrix]]]];
    value = Min[values];
    If[!NumericQ[value] || value >= 0,
      Message[stretchingEigenvalue::nostretch, values];
      Return[$Failed]
    ];
    value
];

sol[spin_?NumericQ, chi_?NumericQ, L_?NumericQ] := Module[{sols, x},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    sols = Quiet[NSolve[R[x, chi, spin, L] == 0, x, Reals, WorkingPrecision -> 32] /. {{} -> {x -> 0}}];
    x /. sols
];

chisolplus[spin_?NumericQ, chi_?NumericQ] := Module[{sols, x, y},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    sols = Quiet[NSolve[R[x, chi, spin, y] == 0 && dRdr[x, chi, spin, y] == 0 && x > 0 && y > 0, {x, y}, Reals, WorkingPrecision -> 32] /. {{} -> {x -> 0, y -> 0}}];
    Sort[{x, y} /. sols, #1[[2]] > #2[[2]] &][[1]]
];

chisolplusL[spin_?NumericQ, chi_?NumericQ] := Module[{sols, x, y},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    sols = Quiet[NSolve[R[x, chi, spin, y] == 0 && dRdr[x, chi, spin, y] == 0 && x > 0 && y > 0, {x, y}, Reals, WorkingPrecision -> 32] /. {{} -> {x -> 0, y -> 0}}];
    Sort[{x, y} /. sols, #1[[2]] > #2[[2]] &][[1, 2]]
];

getLtde[spin_?NumericQ, chi_?NumericQ, L_?NumericQ] := Module[{rmax, matrix},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    rmax = outerTurningRadius[spin, chi, L];
    If[rmax === $Failed, Return[$Failed]];
    matrix = Quiet[$compiledMatrix[spin, chi, L, rmax, Pi/2]];
    stretchingEigenvalue[matrix]
];

Ltdesol[spin_?NumericQ, chi_?NumericQ, tidal_?NumericQ] := Module[{guess, var},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    guess = chisolplusL[spin, chi];
    var /. Quiet[FindRoot[getLtde[spin, chi, var] + tidal == 0, {var, guess}]]
];

getLtdeThetaMin[spin_?NumericQ, chi_?NumericQ, L_?NumericQ] := Module[{rmax, matrix, tmin},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    rmax = outerTurningRadius[spin, chi, L];
    If[rmax === $Failed, Return[$Failed]];
    tmin = ArcSin[Max[Abs[chi], 10^-5]];
    matrix = Quiet[$compiledMatrix[spin, chi, L, rmax, tmin]];
    stretchingEigenvalue[matrix]
];

LtdesolThetaMin[spin_?NumericQ, chi_?NumericQ, tidal_?NumericQ] := Module[{guess, var},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    guess = chisolplusL[spin, chi];
    var /. Quiet[FindRoot[getLtdeThetaMin[spin, chi, var] + tidal == 0, {var, guess}]]
];

getLtdeAvg[spin_?NumericQ, chi_?NumericQ, L_?NumericQ] :=
  Module[{rmax, um, npts, phiVals, thetaVals, eigenvals},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    rmax = outerTurningRadius[spin, chi, L];
    If[rmax === $Failed, Return[$Failed]];

    (* Analytical substitution: u = sqrt(1-chi^2)*cos(phi)
       removes the 1/sqrt(Theta) singularity exactly.
       The normalization is N = pi/|L|, so the phase-averaged
       eigenvalue is simply (1/pi) * integral_0^pi lam(theta(phi)) dphi
       where theta(phi) = ArcCos[sqrt(1-chi^2)*cos(phi)].
       Midpoint rule with npts nodes (smooth integrand, no singularities). *)
    npts = 15;
    um = Sqrt[Max[1 - chi^2, 10^-10]];
    phiVals = Table[Pi*(k - 0.5)/npts, {k, 1, npts}];
    thetaVals = ArcCos[um*Cos[#]] & /@ phiVals;

    eigenvals = Table[
        stretchingEigenvalue[
          Quiet[$compiledMatrix[spin, chi, L, rmax, th]]
        ],
        {th, thetaVals}
    ];

    If[MemberQ[eigenvals, $Failed], Return[$Failed]];
    Mean[eigenvals]
  ];

LtdesolAvg[spin_?NumericQ, chi_?NumericQ, tidal_?NumericQ] :=
  Module[{guess, var},
    If[initializeTDERate[] === $Failed, Return[$Failed]];
    guess = chisolplusL[spin, chi];
    var /. Quiet[FindRoot[getLtdeAvg[spin, chi, var] + tidal == 0, {var, guess}]]
  ];

End[];
EndPackage[];
