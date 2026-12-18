(* ::Package:: *)
(* run_0001_seeds.wl -- ASCII runner for 0001_seeds_export.wl (stage ladder
   exports: geew3p / shrink stages via B2T_STAGE_SPEC env).
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead (run_0002
   precedent). $InputFileName still points at this runner during
   ToExpression, so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "0001_seeds_export.wl"}], "Text", CharacterEncoding -> "UTF8"]];
