(* ASCII runner：中文 .wl 直接 -file 会双重编码，经 Import UTF8 + ToExpression。 *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName], "0421_build_direct_eqns.wl"}], "Text", CharacterEncoding -> "UTF8"]];
