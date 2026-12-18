(* ::Package:: *)
(* run_0502_export.wl —— 02_export 的 ASCII runner：
   wolframscript 对含中文注释的 .wl 双重编码损坏文件内容，故经本 runner 以
   UTF-8 文本读入再 ToExpression 执行（与 run_0200_de_export.wl 同款）。 *)
ToExpression[Import[FileNameJoin[{DirectoryName[$InputFileName],
    "0502_export.wl"}], "Text", CharacterEncoding -> "UTF8"]];
