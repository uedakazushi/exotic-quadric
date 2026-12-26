# 高次元のエキゾチックなアフィン球面

2026-12-26 / v0.1（GitHub main 管理、未査読）

[研究方針](00_research_plan.md) → [作業指示](AGENTS.md) → [研究草稿](papers/exotic-quadric.tex)→ [ノート](01_research_notes.md)。

標準二次超曲面と微分同相なアフィン多様体について、代数的、双正則、完全シンプレクティックな同型を比較する。正本はこのリポジトリの main。sl2-logcy の三次元のアフィン修正の非同型定理には依存しない。定理1.1–1.3、6.1 と系5.3、6.2 は証明案。査読、形式証明、新規性確定は未了。

## 再現方法

- TeX Live の LuaLaTeX、LuaTeX-ja、原ノ味フォント、latexmk を使う。文献は原稿末に収録。ルートで `latexmk -norc -r .latexmkrc papers/exotic-quadric.tex`。PDF と SyncTeX の出力先は build/。同梱の VS Code 設定は LaTeX Workshop 用。
- Python 3 と SymPy（確認版 1.14.0）で `python check.py`。第5節の行列と切断多項式環の積の検算に限る。一般証明は計算に依存しない。
- この版は LuaLaTeX で11頁。VS Code のレシピ相当のコマンドで組版し、参照と出力を点検した。VS Code UI は未確認。

