(* ::Package:: *)

(*
  Reproduce the Kerr tidal-disruption and direct-capture boundaries
  used for the accompanying dissertation.

  Usage from the repository root:

    WolframKernel -script \
      loss_cone_boundaries/reproduce_boundary_curves.wl

  Set TIDAL_RATE_OUTPUT_DIR to select the output directory. Set
  TIDAL_RATE_QUICK=1 to evaluate one Schwarzschild point for a fast
  pipeline test.
*)

scriptDirectory = Replace[
  DirectoryName[$InputFileName],
  "" :> Directory[]
];

Get[FileNameJoin[{scriptDirectory, "tde_rates.wl"}]];
Needs["TDERate`"];
setTDERateBaseDirectory[scriptDirectory];

If[initializeTDERate[] === $Failed,
  Print["ERROR: TDERate initialization failed."];
  Exit[1]
];

quickSetting = Environment["TIDAL_RATE_QUICK"];
quickMode = StringQ[quickSetting] &&
  MemberQ[{"1", "true", "yes"}, ToLowerCase[quickSetting]];
outputSetting = Environment["TIDAL_RATE_OUTPUT_DIR"];

outputDirectory = If[
  StringQ[outputSetting] && StringLength[outputSetting] > 0,
  ExpandFileName[outputSetting],
  FileNameJoin[{scriptDirectory, "generated_output"}]
];

If[! DirectoryQ[outputDirectory],
  CreateDirectory[outputDirectory, CreateIntermediateDirectories -> True]
];

(* Dissertation conventions: a solar-type star, eta=1, and a
   10^7-solar-mass black hole. Preserve the Quantity-based conversion
   used to create the archived dissertation curves. *)
solarMassQuantity = Quantity[1, "SolarMass"];
solarRadiusQuantity = Quantity[1, "SolarRadius"];
blackHoleMassQuantity = 10.^7 solarMassQuantity;

tidalThreshold = QuantityMagnitude@UnitConvert[
  Quantity[1, "GravitationalConstant"]^3 solarMassQuantity blackHoleMassQuantity^2/
  (Quantity[1, "SpeedOfLight"]^6 solarRadiusQuantity^3)
];

If[quickMode,
  spins = {0.};
  ltdeXValues = {0.};
  lcapXValues = {0.};
  Print["Quick mode: evaluating one Schwarzschild point."],
  spins = {0., 0.5, 0.99};
  ltdeXValues = Subdivide[-0.99, 0.99, 100];
  lcapXValues = Subdivide[-0.99, 0.99, 120]
];

requireNumeric[value_, label_String] := If[
  NumericQ[value],
  N[value],
  Print["ERROR: non-numerical result for ", label, ": ", InputForm[value]];
  Exit[2]
];

Print["Computing L_tde(x) for spins ", spins, "..."];
ltdeResults = Association@Table[
  spin -> Table[
    requireNumeric[
      Ltdesol[spin, x, tidalThreshold],
      "L_tde(a=" <> ToString[spin] <> ", x=" <> ToString[x] <> ")"
    ],
    {x, ltdeXValues}
  ],
  {spin, spins}
];

Print["Computing L_cap(x) for spins ", spins, "..."];
lcapResults = Association@Table[
  spin -> Table[
    requireNumeric[
      chisolplusL[spin, x],
      "L_cap(a=" <> ToString[spin] <> ", x=" <> ToString[x] <> ")"
    ],
    {x, lcapXValues}
  ],
  {spin, spins}
];

ltdeRows = Flatten[
  Table[
    <|
      "spin" -> N[spin],
      "x" -> N[ltdeXValues[[k]]],
      "chi" -> N[ltdeXValues[[k]]],
      "Ltde" -> N[ltdeResults[spin][[k]]],
      "mbh_over_msolar" -> 10.^7
    |>,
    {spin, spins}, {k, Length[ltdeXValues]}
  ],
  1
];

lcapRows = Flatten[
  Table[
    <|
      "spin" -> N[spin],
      "x" -> N[lcapXValues[[k]]],
      "chi" -> N[lcapXValues[[k]]],
      "Lcap" -> N[lcapResults[spin][[k]]]
    |>,
    {spin, spins}, {k, Length[lcapXValues]}
  ],
  1
];

ltdeFile = FileNameJoin[{outputDirectory, "ltdesol_vs_x.json"}];
lcapFile = FileNameJoin[{outputDirectory, "lcap_vs_x.json"}];

Export[
  ltdeFile,
  <|
    "meta" -> <|
      "description" -> "Equatorial-pericentre tidal-disruption boundary",
      "black_hole_mass_solar" -> 10.^7,
      "stellar_mass_solar" -> 1.,
      "stellar_radius_solar" -> 1.,
      "eta" -> 1.,
      "tidal_threshold" -> N[tidalThreshold]
    |>,
    "spins" -> spins,
    "xValues" -> N[ltdeXValues],
    "rows" -> ltdeRows
  |>,
  "RawJSON"
];

Export[
  lcapFile,
  <|
    "meta" -> <|
      "description" -> "IBSO direct-capture boundary",
      "energy" -> 1.
    |>,
    "spins" -> spins,
    "xValues" -> N[lcapXValues],
    "rows" -> lcapRows
  |>,
  "RawJSON"
];

Print["Wrote:"];
Print["  ", ltdeFile];
Print["  ", lcapFile];

If[! quickMode,
  ltdePlot = ListLinePlot[
    Table[Transpose[{ltdeXValues, ltdeResults[spin]}], {spin, spins}],
    Frame -> True,
    Axes -> False,
    FrameLabel -> {"x = L_z/L", "L_tde"},
    PlotLegends -> ("a = " <> ToString[#] & /@ spins),
    PlotRange -> All,
    ImageSize -> 560
  ];

  lcapPlot = ListLinePlot[
    Table[Transpose[{lcapXValues, lcapResults[spin]}], {spin, spins}],
    Frame -> True,
    Axes -> False,
    FrameLabel -> {"x = L_z/L", "L_cap"},
    PlotLegends -> ("a = " <> ToString[#] & /@ spins),
    PlotRange -> All,
    ImageSize -> 560
  ];

  Export[FileNameJoin[{outputDirectory, "ltde_curves.pdf"}], ltdePlot];
  Export[FileNameJoin[{outputDirectory, "lcap_curves.pdf"}], lcapPlot];
  Print["  ", FileNameJoin[{outputDirectory, "ltde_curves.pdf"}]];
  Print["  ", FileNameJoin[{outputDirectory, "lcap_curves.pdf"}]]
];
