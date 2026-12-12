# pytrans

競技プログラミング用のPythonサブセットをC++へ変換する、決定的なルールベースのツールです。変換処理はPython標準ライブラリだけで動作し、AIやネットワークを使用しません。Python全体の互換性を提供するものではありません。

## 必要な環境

- Python 3.10以降、または対応するPyPy。
- 生成C++のコンパイルには、C++20とGCC/Clang系の整数拡張（`__int128` など）に対応するコンパイラ。
- 既定のnative自動多倍長整数方式には、Boost Multiprecisionのヘッダ。

CLIのコンパイラ既定値は `c++` です。`--compiler` で変更できます。Boostをコンパイラから参照できるように設定してください。Homebrewの `/opt/homebrew/include/boost` が存在する場合、CLIはincludeパスを自動追加します。

## 使い方

`pytrans/` の親ディレクトリ（公開リポジトリのルート）から実行します。次の例では、同じ場所に `main.py` と比較用の入力 `sample.in` を用意します。

```sh
python3 -B -m pytrans check main.py --target native
python3 -B -m pytrans emit main.py --target native -o main.cpp
python3 -B -m pytrans build main.py --target native -o main
python3 -B -m pytrans diff main.py --target native --input sample.in --python pypy3
python3 -B -m pytrans explain main.py
```

`emit` はC++ソースを出力し、`build` は実行ファイルまで作成します。`diff` は指定した入力でPython版と生成版の出力を比較します。既定は出力のバイト一致、`--tokens` 指定時は空白区切りの比較です。`explain` は型解析の概要を表示します。

型注釈は任意です。リテラル、組み込み関数、コンテナ操作、関数呼び出し元から型を推論します。対応外の構文や解決できない型は変換エラーになります。変換に成功しても、対象の入力・値域で元のPythonと同じ結果になることを確認してください。

## 変換方式と整数

CLIで `--target` を省略すると従来方式の `cpp` が選ばれます。上の例では明示的に `native` を指定しています。

| 指定 | 整数の扱い |
| --- | --- |
| `--target native` | 通常は64bitで保持し、必要な演算でBoostの多倍長整数へ昇格する `Int` 方式。 |
| `--target native --native-int int64` | 固定64bit方式。Boost不要。通常の整数演算は中間結果も64bitに収まることが前提。 |
| `--target cpp` | 従来の変換方式。整数は符号付き64bit。 |
| `--target native --native-int int` / `"long long"` | 基本構文だけを扱う旧ネイティブ方式。 |
| `--target codon` | 対応範囲を検査してCodon用ソースを出力。ビルドには別途Codon環境が必要。 |

整数の契約、旧方式の制限、C++ライブラリ置換については [NATIVE.md](NATIVE.md) を参照してください。

## 対応範囲と制限

現在の主な対応範囲は、整数・浮動小数点数・文字列・リスト・tuple・deque・set・挿入順を保つdict、`defaultdict(int/list/set/dict/str/bool/float)`と引数なしlambda factory、`None`を含むOptional値、関数、再帰、デフォルト引数、`if`、`for`、`while`、ループの`else`、`range`、`enumerate`、`zip`、1段のlist/set/dict内包表記とジェネレータ式です。継承のない通常クラスについて、`__init__`、インスタンス属性、メソッド、`@staticmethod`、`__len__`、`__getitem__`、`__setitem__`、`__contains__`、`__str__`を変換できます。負の添字とstep付きslice・slice代入、`del`、固定長のsequence unpack、`print(*values)`、`reversed`、`all`、`any`、`pow`の剰余形式、`divmod`、`bit_length`、`bin`、`join`、`bisect`、`heapq`、`math`にも対応します。

局所関数は外側の値を引数に変換して扱います。単純なf-string・`str.format`の`{}`、`sorted`と`list.sort`の単一引数lambdaキー、`range(...)[::-1]`などのrangeスライス、tupleの反復、`bytes`の整数要素、整数用`array`の`i/I/H`型コード、`bytearray`のゼロ初期化と整数配列操作、`randint`・`randrange`・63bitまでの`getrandbits`、`math`の基本的な三角関数にも対応します。整数用`array`は生成C++で64bit整数のvectorとして扱うため、元の型コードの値域内で動作するコードを対象にします。動的な`tuple(sequence)`は添字参照用の配列として変換するため、tupleの不変性を利用するコードは対象外です。

競技プログラミング用テンプレートでよく使われる、`input = lambda: sys.stdin.readline().rstrip()`と、文字列バッファへ追加する独自`print`関数も認識します。この形式では生成C++から標準出力へ直接書き出し、末尾のバッファflushは省略します。文字列グリッドの転置で生じる`list[str]`と`list[list[char]]`の変換にも対応します。

名前で直接呼び出すユーザー定義関数では、位置引数とキーワード引数を併用できます。途中の引数を省略する場合はリテラルの既定値に対応します。メソッドへのキーワード指定、一般の可変長引数や `**kwargs` の展開は対象外です。整数要素を読み書きするクラスでは、`bit[i] += x` などを添字の評価、取得、更新、書き戻しの順で変換します。

`for p in permutations(values)` のように `itertools.permutations` の全長順列を変数1個で受け取れます。リスト・deque・文字列・range を入力とし、元の位置順に順列を1つずつ列挙します。要素が重複していても位置を区別します。結果は可変長の配列として扱うため、tuple 固有の表示やハッシュを利用する処理、長さを指定した部分順列は対象外です。

`for i in range(T)` で上限が変わらず、カウンタの再代入やループ外での参照がない場合、生成コードでは `i` を直接ループ変数にします。native 方式では値域と使い方から安全と判定できる場合に `for (int i = 0; i < T; i++)` を使い、入力から得た上限などでは `i64` または `Int` を使います。ループ内で `bit += 1` などと書いても次の反復に影響しないよう、カウンタを分ける場合は元の変数名に `_roop` を付けます。例えば `for bit in range(1 << N)` のカウンタは `bit_roop`、上限は `bit_stop` になります。名前が重なる場合は `bit_roop_2` のように番号を付けます。

入力の展開、内包表記、反復、出力などの一時変数にも、元の変数名と役割を使います。例えば `N, M = map(int, input().split())` の読み取り結果は `N_M_values`、`B = [x * x for x in A]` の各要素は `x_item`、内包表記の結果は `B_result` です。対応する変数名がない場合は役割から名前を付けます。元のコードの変数や引数と重なる場合は `x_item_2` のように番号を付けます。

単純な整数引数の `sum(range(...))` は等差数列の和で求めます。数値リストの `sum(a[l:r])` は単純な境界のとき、区間をコピーせずに加算します。負の整数リテラルを指数にした `10 ** -6` や `pow(2, -3)` は浮動小数点数として扱います。

`print(..., flush=True)` や `sys.stdin.isatty()` を使うプログラムでは、入力を1行ずつ読みます。端末判定には POSIX の `isatty` が必要です。端末かどうかで同名の `def ask(*args)` を切り替え、先頭の文字列で分岐して残りを展開する形式は、呼び出し側のコマンドが文字列リテラルの場合に限り、引数の数とコマンドごとに関数を生成できます。

メソッド内の局所関数は、引数と戻り値に型注釈があれば後から定義する関数を呼び出せます。コンストラクタに渡された関数の戻り値を格納する `None` 初期化済みの配列では、複数のタプル型を `std::variant` で区別します。異なる型から直接要素を読む場合は、全候補に共通する型と位置の定数添字を使ってください。

単純な変数に入ったスカラー要素の列を `zip` で束ねる場合、直接の for ループと、対応する `sum`・`min`・`max`・`all`・`any` のジェネレータ式では、短い列の末尾まで添字を進めます。各組の一時配列は作りません。生成した C++ では、予約語や他の識別子と衝突しない範囲でジェネレータ変数と局所関数の名前を保持します。

数値の `sum([式 for ...])` は、対応する1段の内包表記を直接加算するループに変換します。単純な列を `enumerate` で走査する集計も、添字と要素の組を配列に保存せずに処理できます。`any` と `all` にリスト内包表記を渡した場合は、元の全要素を評価します。native方式では、呼び出し元から参照されない関数の出力を省き、単純なタプルの展開には `std::tie` を使います。

タプルをキーにした辞書を局所関数から更新する処理、優先度とリストを組にしたヒープ要素、クラスに渡してタプル同士を結合する関数の型推論に対応します。ヒープの異種要素は固定長タプルとして扱うため、取り出した組自体の変更には対応しません。整数で初期化した数値表でも、小数を加算する場合は表全体を `double` として扱います。整数のままの要素の表示や、大きな整数の精度がPythonと異なる場合があります。

継承、`@staticmethod`以外のクラス／メソッドデコレータ、`yield`を使うイテレータ、例外処理、`with`、一般のlambda、一般の複数段の内包表記は未対応です。リスト引数の再束縛は、元のリストを変更しないと判定できる場合に限りコピーして扱います。f-stringの書式指定にも未対応です。従来の `--target cpp` ではPythonの整数が符号付き64bitになるため、その範囲に収まるコードを対象にします。新しいnative方式のIntについてはNATIVE.mdを参照してください。

`--target codon`は、対応範囲を検査した入力をCodon用ソースとして出力します。Codonのビルド環境がある場合は`build`で実行ファイルまで作成できます。

## 同梱サンプル

[contest/](contest/README.md) には整数配列の合計を求める小さなサンプルがあります。リポジトリのルートから次を実行します。

```sh
python3 -B pytrans/contest/run.py
pypy3 -B pytrans/contest/make_testcase.py
```

`run.py` は `contest/input.py` を読み、`contest/output.cpp` を上書きします。生成C++の先頭には変換元のコードをコメントとして含めます。比較スクリプトは、生成済みC++とPythonの出力をseed固定の100入力で確認します。詳細は[サンプルの説明](contest/README.md)を参照してください。

## Python API

リポジトリのルートからimportできます。

```python
from pytrans import transpile_native_cpp

source = "a, b = map(int, input().split())\nprint(a + b)\n"
cpp = transpile_native_cpp(source, "main.py")
fixed_cpp = transpile_native_cpp(source, "main.py", int_type="int64")
```

APIは生成C++を文字列で返します。ファイルへの保存やコンパイルは呼び出し側で行います。

## ライセンス

[CC0 1.0 Universal](LICENSE)。
