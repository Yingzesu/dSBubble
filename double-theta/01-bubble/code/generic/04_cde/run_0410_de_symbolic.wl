(* run_0410_de_symbolic.wl -- ASCII runner for 0410_de_symbolic.wl.
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead (run_0211
   precedent). $InputFileName still points at this runner during ToExpression,
   so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "0410_de_symbolic.wl"}], "Text", CharacterEncoding -> "UTF8"]];
