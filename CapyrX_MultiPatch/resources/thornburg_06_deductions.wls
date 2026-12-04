#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Thornburg06 coordinates: six equiangular wedges, without a central cube.

   Usage: wolframscript -file thornburg_06_deductions.wls

   The coordinates follow J. Thornburg, gr-qc/0306056, as adapted in the
   unnumbered equations on pages 20-21 of gr-qc/0507004 and Eq. (14) of
   arXiv:0712.0353. They are the same as the Thornburg04nc system of the Llama
   thorn, up to a rescaling of the local coordinates to [-1, 1] and the
   orientation of each patch.

   Local coordinates (a, b, c) are in [-1, 1]^3 on the nominal patch.
   - a and b are equiangular: the physical angle is a * Pi/4, so a uniform grid
     in a is uniform in angle. The gnomonic coordinate is ta = Tan[a Pi/4].
   - c is linear in the radius, from r0 (c = -1) to r1 (c = 1).

   Outputs thornburg_06.mx, holding the local to global maps (px, mx, py, my,
   pz, mz) and global to local maps (Ipx, Imx, Ipy, Imy, Ipz, Imz). Every map
   is checked symbolically to be the inverse of its partner. *)

ClearAll["Global`*"];

$scriptDir = DirectoryName[$InputFileName];

(* ::Section:: *)
(* Local to global *)

(* The maps are first written in the gnomonic coordinates (ta, tb), where the
   inversion is algebraic, and then expressed in the equiangular (a, b). *)
toEquiangular = {ta -> Tan[a Pi/4], tb -> Tan[b Pi/4]};

radius = (1/2) (r0 (1 - c) + r1 (1 + c));
core = radius/Sqrt[1 + ta^2 + tb^2];

gnomonic = <|
  "px" -> {1, tb, ta} core,
  "mx" -> {-1, -tb, ta} core,
  "py" -> {-tb, 1, ta} core,
  "my" -> {tb, -1, ta} core,
  "pz" -> {-ta, tb, 1} core,
  "mz" -> {ta, tb, -1} core
|>;

px = gnomonic["px"] /. toEquiangular;
mx = gnomonic["mx"] /. toEquiangular;
py = gnomonic["py"] /. toEquiangular;
my = gnomonic["my"] /. toEquiangular;
pz = gnomonic["pz"] /. toEquiangular;
mz = gnomonic["mz"] /. toEquiangular;

(* ::Section:: *)
(* Global to local *)

(* Tan is a bijection from (-Pi/2, Pi/2) onto the reals, so on a < 2
   a = (4/Pi) ArcTan[ta] is the unique inverse of ta = Tan[a Pi/4]. *)
inverse[name_, assumptions_] := Module[{sol},
  sol = FullSimplify[
    Flatten[Solve[gnomonic[name] == {x, y, z}, {ta, tb, c}]],
    Join[{Element[{x, y, z}, Reals]}, assumptions]];
  {(4/Pi) ArcTan[ta], (4/Pi) ArcTan[tb], c} /. sol
];

Ipx = inverse["px", {x > 0}];
Imx = inverse["mx", {x < 0}];
Ipy = inverse["py", {y > 0}];
Imy = inverse["my", {y < 0}];
Ipz = inverse["pz", {z > 0}];
Imz = inverse["mz", {z < 0}];

(* ::Section:: *)
(* Checks *)

localAssumptions = {-1 < a < 1, -1 < b < 1, -1 <= c <= 1, 0 < r0 < r1};

checkInverse[name_, l2g_, g2l_, sideAssumption_] := Module[{g2lOfL2g, l2gOfG2l},
  g2lOfL2g = FullSimplify[(g2l /. Thread[{x, y, z} -> l2g]) - {a, b, c},
    localAssumptions];
  l2gOfG2l = FullSimplify[(l2g /. Thread[{a, b, c} -> g2l]) - {x, y, z},
    {Element[{x, y, z}, Reals], sideAssumption, 0 < r0 < r1}];
  If[g2lOfL2g =!= {0, 0, 0} || l2gOfG2l =!= {0, 0, 0},
    Print["Inverse check FAILED for ", name, ": ", g2lOfL2g, " ", l2gOfG2l];
    Exit[1]];
  Print["Inverse check passed for ", name];
];

checkInverse["px", px, Ipx, x > 0];
checkInverse["mx", mx, Imx, x < 0];
checkInverse["py", py, Ipy, y > 0];
checkInverse["my", my, Imy, y < 0];
checkInverse["pz", pz, Ipz, z > 0];
checkInverse["mz", mz, Imz, z < 0];

(* ::Section:: *)
(* Saving *)

DumpSave[FileNameJoin[{$scriptDir, "thornburg_06.mx"}],
  {px, mx, py, my, pz, mz, Ipx, Imx, Ipy, Imy, Ipz, Imz}];
