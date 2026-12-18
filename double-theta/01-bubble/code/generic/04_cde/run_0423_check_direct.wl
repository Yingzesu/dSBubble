(* ASCII runner：中文 .wl 直接 -file 会双重编码，经 Import UTF8 + ToExpression。 *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName], "0423_check_direct.wl"}], "Text", CharacterEncoding -> "UTF8"]];
