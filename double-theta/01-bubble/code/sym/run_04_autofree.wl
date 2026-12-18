(* ::Package:: *)
(* run_04_autofree.wl -- ASCII runner for 04_bubble2theta_dia_autofree_export.wl
   (stage ladder exports: shrink/expand stages via SYM_STAGE_SPEC env).
   wolframscript -file double-encodes non-ASCII (Chinese comments) under the
   ANSI code page; import the target as UTF-8 text instead (run_0001
   precedent). $InputFileName still points at this runner during
   ToExpression, so the target's own path resolution is unaffected. *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
   "04_bubble2theta_dia_autofree_export.wl"}], "Text", CharacterEncoding -> "UTF8"]];
