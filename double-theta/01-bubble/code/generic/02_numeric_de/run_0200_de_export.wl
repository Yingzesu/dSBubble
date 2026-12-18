(* ::Package:: *)
(* run_0200_de_export.wl -- ASCII runner for 0200_de_export.wl (generic line
   step-2 formal DE export; stage via B2T_DE_STAGE_SPEC env).
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead (run_0001_seeds.wl
   precedent). $InputFileName still points at this runner during ToExpression,
   so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "0200_de_export.wl"}], "Text", CharacterEncoding -> "UTF8"]];
