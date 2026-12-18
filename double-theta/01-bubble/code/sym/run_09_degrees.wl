(* ::Package:: *)
(* run_09_degrees.wl -- ASCII runner for 09_bubble2theta_dia_scale_degrees.wl
   (sym line Euler/scaling degrees of the certified masters; SYM_DEG_OUT env).
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead (run_04_autofree
   precedent). $InputFileName still points at this runner during ToExpression,
   so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "09_bubble2theta_dia_scale_degrees.wl"}], "Text", CharacterEncoding -> "UTF8"]];
