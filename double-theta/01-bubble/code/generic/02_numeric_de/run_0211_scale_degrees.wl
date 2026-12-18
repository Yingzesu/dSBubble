(* run_0211_scale_degrees.wl -- ASCII runner for 0211_scale_degrees.wl.
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead (run_0201
   precedent). $InputFileName still points at this runner during ToExpression,
   so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "0211_scale_degrees.wl"}], "Text", CharacterEncoding -> "UTF8"]];
