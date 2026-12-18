(* ::Package:: *)
(* run_07_de.wl -- ASCII runner for 07_bubble2theta_dia_de_export.wl (sym line
   step-2 formal DE export on the certified 14-master basis; stage via
   SYM_STAGE_SPEC env). wolframscript -file double-encodes non-ASCII (Chinese
   comments) under the ANSI code page; import the target as UTF-8 text instead
   (run_04_autofree precedent). $InputFileName still points at this runner
   during ToExpression, so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "07_bubble2theta_dia_de_export.wl"}], "Text", CharacterEncoding -> "UTF8"]];
