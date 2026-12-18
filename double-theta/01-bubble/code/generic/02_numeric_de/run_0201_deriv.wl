(* run_0201_deriv.wl -- ASCII runner for 0201_derivative_relations.wl.
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead. $InputFileName
   still points at this runner during ToExpression, so the target's own
   $InputFileName-based path resolution is unaffected only when this runner
   sits in the same directory as the target (run_0002_geew4.wl precedent). *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "0201_derivative_relations.wl"}], "Text", CharacterEncoding -> "UTF8"]];
