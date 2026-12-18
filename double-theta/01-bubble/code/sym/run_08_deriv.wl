(* ::Package:: *)
(* run_08_deriv.wl -- ASCII runner for 08_bubble2theta_dia_derivatives.wl (sym
   line derivative relations; B2T_DERIV_INPUT / B2T_DERIV_TSV env).
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead (run_04_autofree
   precedent). $InputFileName still points at this runner during ToExpression,
   so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "08_bubble2theta_dia_derivatives.wl"}], "Text", CharacterEncoding -> "UTF8"]];
