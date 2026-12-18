(* ::Package:: *)
(* paths.wl -- 统一路径配置加载器（Wolfram，通用，不含任何路径值）。
   任务根目录不写死：本加载器在 common/ 下，根＝自身文件 $InputFileName
   的上上级目录（可用环境变量 DSIBP_CDE_ROOT 覆盖）。读取同目录 paths.cfg，
   填充全局关联 Paths 与取值函数 P["KEY"]。绝对路径（盘符 X: 或开头 /）
   原样保留；其余相对任务根用 FileNameJoin 解析。换机 / 搬迁项目零改动。

   调用方（.wl 脚本顶部）写法——先回溯到任务根，再 Get 本加载器：
       scriptDir = DirectoryName[$InputFileName];
       dsCdeRoot = FileNameJoin[{scriptDir, "..", ".."}];   (* ".." 个数＝脚本深度 *)
       Get[FileNameJoin[{dsCdeRoot, "common", "paths.wl"}]];
       outDir = P["STAGE_GEEW4LS"];
   之后一律用 P[...] 取路径，不再在脚本里写路径字面量。挪脚本只改回溯级数。 *)

dsCdeRoot = If[StringQ[Environment["DSIBP_CDE_ROOT"]] &&
     StringLength[Environment["DSIBP_CDE_ROOT"]] > 0,
    Environment["DSIBP_CDE_ROOT"],
    DirectoryName[DirectoryName[$InputFileName]]];

PathsRaw = <||>;

(* 去掉行内 '#' 注释、按第一个 '=' 拆 KEY/VALUE；空行或无 '=' 返回 Null。 *)
PathsParseLine[line_String] := Module[{l, pos, kv},
   l = line;
   pos = StringPosition[l, "#", 1];
   If[pos =!= {}, l = StringTake[l, pos[[1, 1]] - 1]];
   l = StringTrim[l];
   If[StringLength[l] == 0, Return[Null]];
   If[! StringContainsQ[l, "="], Return[Null]];
   kv = StringSplit[l, "="];
   {StringTrim[kv[[1]]], StringTrim[StringRiffle[Rest[kv], "="]]}];

PathsIngest[line_String] := Module[{r = PathsParseLine[line]},
   If[r =!= Null, PathsRaw[r[[1]]] = r[[2]]]];

PathsCfgFile = FileNameJoin[{dsCdeRoot, "common", "paths.cfg"}];
PathsCfgLines = Import[PathsCfgFile, "List", CharacterEncoding -> "UTF8"];
If[! ListQ[PathsCfgLines],
  Print["[paths.wl] FAIL: cannot read ", PathsCfgFile];
  PathsCfgLines = {}];
Scan[PathsIngest, PathsCfgLines];

(* 任务根＝加载器按自身位置推出；配置里已不再写 PROJECT_ROOT。 *)
PathsRoot = dsCdeRoot;

(* 绝对（盘符或开头 /）原样；否则相对任务根解析。 *)
PathsResolve[v_String] :=
  If[StringMatchQ[v, (LetterCharacter ~~ ":" ~~ __) | ("/" ~~ __)],
   v, FileNameJoin[{PathsRoot, v}]];

Paths = <||>;
Do[Paths[k] = PathsResolve[PathsRaw[k]], {k, Keys[PathsRaw]}];
Paths["PROJECT_ROOT"] = PathsRoot;   (* 根由加载器从自身位置推出，不写进配置 *)

P[key_String] := Lookup[Paths, key, Missing["key", key]];
