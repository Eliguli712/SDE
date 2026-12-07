# HAL / arXiv 提交准备

交付位置：`dist/`。这是本地验证过的作者稿和源码包，尚未替作者提交 HAL 或 arXiv。

## HAL

- 主文件：`qfi_concurrent_noise_hal.pdf`，完整论文，A4，11pt，单栏，24mm 页边距。
- 源文件：`hal_sources.zip`，解压后的根目录只有一个主 `.tex` 文件，包含字体、图和验证记录。
- 可复现附件：`replication.zip`，包含 Python、Lean、依赖版本及构建脚本，不包含缓存或虚拟环境。
- 文献类型建议：预印本；语言：英语；学科：量子物理，必要时增加计算机逻辑相关分类。
- 作者和单位沿用原稿：Haocheng Han；Courant Institute of Mathematical Sciences, New York University。
- 元数据草稿：`submission_metadata.json`；摘要见 LaTeX 中的 abstract。

HAL 接受作者稿 PDF 和 LaTeX 源码，没有为一般预印本强制规定此处采用的具体字号、边距或页数。
源码首行显式指定 XeLaTeX；源码包已在独立目录完成本地编译兼容性检查。
提交时仍需作者核实署名、单位和版权，并选择文件的再利用许可；当前包没有替作者指定新许可。
HAL 的技术与法律审核决定实际收录结果，本地编译检查不等于投稿成功。

官方说明：
- https://doc.hal.science/deposer/
- https://doc.hal.science/deposer/les-options-pour-le-depot-de-fichier/
- https://doc.hal.science/aspects-juridiques/conditions-de-reutilisation/

## arXiv

请由作者在 Start 步骤选择分发许可并接受提交协议。上传 `arxiv_sources.zip` 后，在 Check
Files 中选择 XeLaTeX 和入口文件 `qfi_concurrent_noise_hal.tex`，保留 `records/`、`figures/`
和 `fonts/` 中的编译输入。主分类建议为 `quant-ph`，`cs.LO` 可由作者按稿件范围选择。
核对 arXiv 生成的 PDF、作者、摘要、许可和分类后即可提交。当前稿件只列美国单位，
适合直接投 arXiv。HAL 的转投资格要求至少一名作者隶属法国高等教育或科研机构。

官方源码提交说明：
- https://info.arxiv.org/help/submit_tex.html
- https://info.arxiv.org/help/00README.html
- https://info.arxiv.org/help/policies/submission_agreement.html
- https://doc.hal.science/deposer/transfert-hal-arxiv/

## 论文中已修正或校准的内容

1. 精确解证明中恢复 `L†L = Γ |g><g|` 的缺失系数。
2. 明确最优测量是局部选择；对参数求导时固定该测量。
3. 上界命题写明有限维、控制和 Lindblad 算子的有界及分段连续条件。
4. 大噪声极限同时用导数下界与谱宽上界夹逼，避免仅凭状态收敛推断 QFI 收敛。
5. 零点唯一性和符号分布仅报告有限采样证据，不声称已做连续区间认证。
6. Lean 验证范围明确为解析核心；不把 Python 有限采样测试称为数学证明。
7. 污染率的斜率公式适用于非零相位。零相位时状态块保持纯态，右导数为零。
