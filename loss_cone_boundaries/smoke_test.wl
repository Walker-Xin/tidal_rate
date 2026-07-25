(* Lightweight numerical check for the Kerr boundary package. *)

scriptDirectory = Replace[
  DirectoryName[$InputFileName],
  "" :> Directory[]
];

Get[FileNameJoin[{scriptDirectory, "tde_rates.wl"}]];
Needs["TDERate`"];
setTDERateBaseDirectory[scriptDirectory];

initialized = initializeTDERate[];
lcapSchwarzschild = chisolplusL[0., 0.];
stretchingValue = getLtde[0., 0., 6.];

checks = <|
  "initialization" -> TrueQ[initialized],
  "Schwarzschild L_cap = 4" ->
    TrueQ[Abs[lcapSchwarzschild - 4.] < 10^-8],
  "tidal eigenvalue is stretching (negative)" ->
    TrueQ[NumericQ[stretchingValue] && stretchingValue < 0]
|>;

Scan[Print[First[#], ": ", Last[#]] &, Normal[checks]];
Print["ALL CHECKS PASSED: ", And @@ Values[checks]];

If[! And @@ Values[checks], Exit[1]];
