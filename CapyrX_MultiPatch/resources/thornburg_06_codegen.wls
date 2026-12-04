#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Thornburg06 code generation.

   Usage: wolframscript -file thornburg_06_codegen.wls

   Reads thornburg_06.mx (written by thornburg_06_deductions.wls) and prints the
   bodies of the switch statements in src/thornburg06/thornburg06.cxx:
   local2global, global2local and thornburg06_jacs.

   CarpetX defines
     J(i)(j)     = d a^i / d x^j
     dJ(i)(j, k) = d^2 a^i / (d x^j d x^k)
   dJ(i) is a symmetric matrix, so only the components with j <= k are
   written. *)

$scriptDir = DirectoryName[$InputFileName];
Get[FileNameJoin[{$scriptDir, "thornburg_06.mx"}]];

(* ::Section:: *)
(* Formatting *)

toCHeads[expr_] := expr //. {
  ArcTan[u_] :> atan[u],
  Tan[u_] :> tan[u],
  Power[u_, 1/2] :> sqrt[u],
  Power[u_, -1/2] :> 1/sqrt[u],
  Power[u_, n_Integer /; n > 1] :> pow[u, n],
  Power[u_, n_Integer /; n < -1] :> 1/pow[u, -n],
  Power[u_, q_Rational /; q > 0] :> pow[u, N[q]],
  Power[u_, q_Rational /; q < 0 && q =!= -1/2] :> 1/pow[u, -N[q]]
};

toC[expr_] := Module[{str},
  str = ToString[toCHeads[expr], CForm];
  str = StringReplace[str, RegularExpression["\\bPi\\b"] -> "M_PI"];
  If[StringContainsQ[str, RegularExpression["\\b[A-Z][A-Za-z]*\\("]],
    Print["Untranslated Mathematica function in: ", str];
    Exit[1]];
  str
];

(* ::Section:: *)
(* Patches, in the order of the switch statements *)

patches = {
  {"plus_x", px, Ipx, x > 0},
  {"plus_y", py, Ipy, y > 0},
  {"minus_x", mx, Imx, x < 0},
  {"minus_y", my, Imy, y < 0},
  {"plus_z", pz, Ipz, z > 0},
  {"minus_z", mz, Imz, z < 0}
};

globalVars = {x, y, z};

caseBlock[name_, lines_] := StringJoin[
  "case PatchPiece::", name, ":\n",
  Map[If[# === "", "\n", "  " <> # <> "\n"] &, lines],
  "  break;\n"
];

(* ::Section:: *)
(* Local to global *)

Print["// ---- local2global ----"];
Do[
  Print[caseBlock[p[[1]],
    Table["global_coords(" <> ToString[i - 1] <> ") = " <> toC[p[[2]][[i]]] <> ";",
      {i, 1, 3}]]],
  {p, patches}];

(* ::Section:: *)
(* Global to local *)

Print["// ---- global2local ----"];
Do[
  Print[caseBlock[p[[1]],
    Table["local_coords(" <> ToString[i - 1] <> ") = " <> toC[p[[3]][[i]]] <> ";",
      {i, 1, 3}]]],
  {p, patches}];

(* ::Section:: *)
(* Jacobians and Jacobian derivatives *)

Print["// ---- thornburg06_jacs ----"];
Do[
  Module[{g2l = p[[3]], assumptions, jac, djac},
    assumptions = {Element[globalVars, Reals], p[[4]], 0 < r0 < r1};
    jac = Flatten@Table[
      "J(" <> ToString[i - 1] <> ")(" <> ToString[j - 1] <> ") = " <>
        toC[FullSimplify[D[g2l[[i]], globalVars[[j]]], assumptions]] <> ";",
      {i, 1, 3}, {j, 1, 3}];
    djac = Flatten@Table[
      If[j <= k,
        "dJ(" <> ToString[i - 1] <> ")(" <> ToString[j - 1] <> ", " <>
          ToString[k - 1] <> ") = " <>
          toC[FullSimplify[D[g2l[[i]], globalVars[[j]], globalVars[[k]]],
            assumptions]] <> ";",
        Nothing],
      {i, 1, 3}, {j, 1, 3}, {k, 1, 3}];
    Print[caseBlock[p[[1]], Join[jac, {""}, djac]]]
  ],
  {p, patches}];
