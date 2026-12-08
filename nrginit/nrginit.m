(*
  "NRG Ljubljana" - Numerical renormalization group code

  Copyright (C) 2005-2026 Rok Zitko

     This program is free software; you can redistribute it and/or modify
     it under the terms of the GNU General Public License as published by
     the Free Software Foundation; either version 2 of the License, or
     (at your option) any later version.

     This program is distributed in the hope that it will be useful,
     but WITHOUT ANY WARRANTY; without even the implied warranty of
     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
     GNU General Public License for more details.

     You should have received a copy of the GNU General Public License
     along with this program; if not, write to the Free Software
     Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301 USA

   Contact information:
   Rok Zitko
   F1 - Theoretical physics
   "Jozef Stefan" Institute
   Jamova 39
   SI-1000 Ljubljana
   Slovenia

   rok.zitko@ijs.si
*)

(* Test and fixture generation use the bundled packages. Calculation-local modules
   are still resolved by loadmodule; ordinary user runs keep their overrides. *)
PACKAGEPATH = If[Environment["NRG_INIT_NO_USER_MODULES"] === "1", {NRGDIR}, {"~", "~/nrg", NRGDIR}];

(**************************************************************)

Print["NRG Ljubljana -- initialization code"];
Print["Dir: ", Directory[]];
Print["Path: ", PACKAGEPATH];
SYMTYPE = "runtime";

(* Load sneg first! *)
Get["sneg.m", Path->PACKAGEPATH];

If[Get["initialparse.m", Path->PACKAGEPATH] == $Failed,
  Print["Can't load initialparse.m"];
  Exit[1];
];

MyPrint["Parsing parameters"];
If[parse["param"] == $Failed,
  Print["Failed parsing parameter file."];
  Exit[1];
];
PARSED=True;

NRGAdaptive = paramdefaultbool["adaptive_broadening", False];
If[NRGAdaptive && !paramdefaultbool["savebins", True],
  Print["adaptive_broadening=true requires savebins=true; omit savebins to use the adaptive default."];
  Exit[1];
];
If[AssociationQ[NRGAdaptiveProbe],
  data["param"]["z"] = "! " <> ToString[NRGAdaptiveProbe["z"], InputForm];
  If[!paramexists["z"], AppendTo[listkeywords["param"], "z"]];
];

Get["initial.m", Path->PACKAGEPATH];

If[NRGAdaptive && Check[Get[FileNameJoin[{NRGDIR, "adaptive.m"}]], $Failed] === $Failed,
  Print["Cannot load the adaptive initializer."]; Exit[1];
];
If[AssociationQ[NRGAdaptiveProbe],
  prepareSeedHamiltonian[];
  Put[adaptiveSnapshot[], NRGAdaptiveProbe["output"]];
  Exit[0],
  makedata["data"]
];

Print["Success!"];
