# 工作包 B · 反例库、认知纠偏与开放问题（Counterexamples & Open Problems）

- **版本号**：v1.0
- **日期**：2026-12-13
- **定位**：严格区分**已证反例（Proved Counterexamples）**、**理论边界警示（Theoretical Caveats）**与**尚未严格证明的开放问题/猜想（Open Problems / Conjectures）**。

---

## 一、五项核心反例（逐一击破直觉误区）

### 反例 1（直接证伪 P0 猜想 `P1-MFP`）：高斯随机效应下提高 $\sigma_\mu$ 永不使 $D_{\text{L-MOM}}$ 翻正
- **被推翻的原始猜想**：`04-decision.md` 第 4.2 节曾猜想，在独立高斯随机效应模型 $R_{i,t} = \mu_i + \varepsilon_{i,t}$ 中存在唯一临界离散度 $\sigma_\mu^* > 0$，使 $\sigma_\mu > \sigma_\mu^*$ 时 $D_{\text{mom}}$ 由负翻正、$\sigma_\mu = \sigma_\mu^*$ 时精确抵消。
- **反例构造与严格证伪**（定理 2A）：取 $N=20, K=5, T=2, L=1, \lambda=1, \sigma=0.05$，则精确数值积分给出 $\kappa(20, 5) \approx 0.258483$，$1 - \kappa \approx 0.741517$。
  - 当 $\sigma_\mu = 0$：$\mathbb{E}[D_{\text{L-MOM}}] = -0.8 \times 0.741517 \times (0 + 0.0025/2) = -0.0007415 < 0$；
  - 当 $\sigma_\mu = 0.05$：$\mathbb{E}[D_{\text{L-MOM}}] = -0.8 \times 0.741517 \times (0.0025 + 0.00125) = -0.0022246 < 0$（负偏幅度反而扩大 **3 倍**！）；
  - 当 $\sigma_\mu = 0.20$：$\mathbb{E}[D_{\text{L-MOM}}] = -0.8 \times 0.741517 \times (0.04 + 0.00125) = -0.024470 < 0$（负偏扩大 **33 倍**！）。
- **核心教训**：事后选池同样压缩了 $\mu_i$ 的截面方差（Conrad–Kaul 项），且压缩比例 $(1-\kappa)$ 恒大于零。**在任何对数凹漂移分布下，$\sigma_\mu$ 抬高 $G(U_{EP})$ 并不等价于抬高 $D = G(U_{EP}) - G(U_{\text{ctrl}})$**——两者甚至反向变动！

---

### 反例 2（击破“极端异方差可制造全期赢家虚假动量”直觉）：任意异方差在全期加总筛选下均满足 $\mathbb{E}[D_{\text{L-MOM}}] < 0$
- **直觉误区**：由 `L001`（BGIR 1992）知单期截断生存 + 截面异方差可产生显著正向虚假动量，故容易猜测若截面波动率离散度足够大（如 95% 资产 $\sigma_L=1$、5% 资产 $\sigma_H=100$，甚至帕累托重尾波动率），全期加总筛选也能被异方差拉成正向 $D_{\text{L-MOM}} > 0$。
- **反例与证伪**（定理 2B）：由截断正态 Stein 恒等式，对任意 $\sigma_i > 0$（只要 $\mathbb{E}[\sigma_i^2] < \infty$）和任意门槛 $\tilde{c} \in \mathbb{R}$，都有
  $$\mathrm{Var}(S \mid S > c) - T\,\mathbb{E}[\sigma^2 \mid S > c] = -\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}]\big(\mathbb{E}[\tilde{S} \mid \tilde{S} > \tilde{c}] - \tilde{c}\big) < 0.$$
  即使把 $\sigma_H / \sigma_L$ 放大到 $10^6$，高波动资产进入赢家池虽然增大了 $\mathrm{Var}(S \mid S>c)$，但同时也把噪声负相依惩罚项 $T\mathbb{E}[\sigma^2 \mid S>c]$ 抬高得**严格更多**！因此全期加总筛选下，纯异方差永远产生负向 $D_{\text{L-MOM}}$。

---

### 反例 3（构造性正向 $D_{\text{L-MOM}} > 0$ 与零点非唯一性）：稀疏右偏“超级明星”两点混合
- **目的**：证明在打破对数凹性后，$\mathbb{E}[D_{\text{L-MOM}}]$ 不仅能够严格为正，而且关于入选比例 $q = K/N$ **不具有唯一零点**。
- **反例构造**（定理 5）：设 $N=100, T=2, L=1, \lambda=1, \sigma=0.05$，漂移服从稀疏右偏混合 $\mu_i = 0.20 \cdot \mathrm{Bernoulli}(0.05)$（仅 5% 为高漂移明星资产，近似 `L064` Bessembinder 极端右偏结构）。
  - $K = 2$（$q = 0.02 < p$）：入选池几乎全是明星资产，内部方差塌缩，$\mathbb{E}[D_{\text{L-MOM}}] \approx -0.00121 < 0$；
  - $K = 15$（$q = 0.15 \approx 3p$）：池内明星占比升至约 $1/3$，漂移方差由总体的 $0.0475 m^2$ 激增至约 $0.222 m^2$（放大 4.7 倍！），$\mathbb{E}[D_{\text{L-MOM}}] \approx +0.00146 > 0$（**严格为正，且事后池动量收益接近对照池的两倍**！）；
  - $K = 80$（$q = 0.80$）：漂移扩张效应减弱至 $O(1-q)$，被普通资产下尾截断的高斯压缩项 $\Theta((1-q)\ln\frac{1}{1-q})$ 反超，$\mathbb{E}[D_{\text{L-MOM}}] \approx -0.00034 < 0$（**第二次穿零翻负**！）；
  - $K = 100$（$q = 1$）：$D_{\text{L-MOM}} \equiv 0$。
- **关键警示**：扫描参数发现一个过零点绝不能据此宣称“存在唯一抵消阈值”，零点个数依赖于分布形态（单穿零、双穿零或永不穿零均可能发生）。

---

### 反例 4（机械镜像陷阱）：`L-MOM` vs `L-REV` 排序翻转不等于一般策略排序翻转
- **问题所在**：对线性相反权重 $a_{i,t}^{\text{L-REV}} = -a_{i,t}^{\text{L-MOM}}$，任意单条路径上恒有 $G_{\text{L-REV}}(U) = -G_{\text{L-MOM}}(U)$，故
  $$\Delta_{\text{MOM,REV}}(U) = G_{\text{L-MOM}}(U) - G_{\text{L-REV}}(U) \equiv 2 G_{\text{L-MOM}}(U).$$
  因此 `L-MOM` 与 `L-REV` 的排序翻转只是单个策略 $G_{\text{L-MOM}}$ 过零的**代数同义反复（mechanical mirror）**。同样，当 $K$ 为偶数且 $q_s=0.5$ 时，多头前一半 `LO-MOM` 与后一半 `LO-REV` 满足 $w_i^{\text{LO-MOM}} + w_i^{\text{LO-REV}} = 2/K$，亦构成精确镜像（$G_{\text{LO-REV}} \equiv -G_{\text{LO-MOM}}$）。
- **严谨解决方案**：
  1. 在所有结果表中将**镜像对**（`L-MOM` vs `L-REV`、对称 `LO-MOM` vs `LO-REV`）与**非镜像对**严格分栏；
  2. 采用**真正非镜像的可实施策略对**检验排序翻转：
     - **`LO-MOM`（或 `LO-TOPQ` 前 25% 动量）vs `IVOL`（历史波动率倒数加权）**；
     - **`LO-REV` vs `IVOL`**（见命题 6B：异方差下 `LO-REV` 获正偏而 `IVOL` 遭负偏，机制完全正交！）；
     - **`POS-MOM`（仅买入过去收益为正的资产）vs `LO-TOPQ` / `IVOL`**。

---

### 反例 5（分布偏离与复利偏离反例）：加总筛选 vs 复利筛选、无界高斯 vs 简单收益下界
- **结构差异**：
  1. 若按几何复利总收益 $W_i = \prod_{t=1}^T (1+R_{i,t}) - 1$ 选池，当 $R_{i,t} = \exp(r_{i,t}) - 1 > -1$（对数正态有界简单收益）时，复利排序等价于**对数收益加总** $\sum_t r_{i,t}$ 排序。虽然对数收益层面仍满足 $r_{i,t} = \frac{1}{T}\sum_\tau r_{i,\tau} + \eta_{i,t}^{(r)}$ 的正交性，但简单收益的非线性变换 $R_{i,t} = e^{r_{i,t}} - 1$ 引入了**内生右偏态与波动率拖拽（Jensen 项 $-\frac{1}{2}\sigma_i^2$）**：
     - 高波动资产的对数收益均值漂移项为 $\tilde\mu_i = \mu_{\log,i} - \frac{1}{2}\sigma_i^2$，复利筛选相对加总筛选会**惩罚高波动资产**（因波动拖拽压低复利总收益）；
     - 同时简单收益本身的右偏性可能略微改变精确闭式值。
  2. 因此，定理 1–5 属于**加总筛选 + 条件高斯精确理论**；**复利筛选与对数正态下界有界简单收益**必须在工作包 C 中单独列出对照表，不可混同为同一理论预测。

---

## 二、未解问题与显式标定的待证猜想（Open Problems & Conjectures）

遵守“无法证明明确标成猜想，严禁伪装为定理”的原则，以下 4 项明确标注为**未获严格解析证明的开放问题**（由工作包 C 蒙特卡洛提供数值证据）：

1. **猜想 C1（一般 $K > 2$ 与多期 $T > 2$ 下可实施多头排序 `LO-MOM` 的恒负性）**：
   命题 6A 仅在 $T=2, K=2$ 下严格证明了 $\mathbb{E}[D_{\text{LO-MOM}}] < 0$ 对所有高斯 $\sigma_\mu \ge 0$ 成立。对于一般 $K \ge 3$ 和多期滚动窗口 $T > 2, L \ge 1$，直觉上因对数凹次序统计量的顺序间距与样本方差同时收缩，我们猜想在模型 M1（高斯随机效应）下 $\mathbb{E}[D_{\text{LO-MOM}}] < 0$ 仍然对一切 $2 \le K < N$ 与 $\sigma_\mu \ge 0$ 成立，但尚未给出高维非平滑秩统计量的解析证明（由工作包 C 大规模模拟检验）。
2. **猜想 C2（相关 $(\mu_i, \sigma_i)$ 模型 M4 下 $\mathbb{E}[D_{\text{L-MOM}}]$ 变号的精确解析边界）**：
   定理 1 (T1.3) 给出了精确分解 $\frac{1}{T^2}(\mathbb{E}[\widehat{\mathrm{Var}}_{EP}(S)] - \mathrm{Var}(S)) - \frac{1}{T}(\mathbb{E}[\overline{\sigma^2}_{EP}] - \mathbb{E}[\sigma^2])$。当 $\mu_i$ 与 $\sigma_i$ 强烈负相关（高漂移资产波动率远低于低漂移资产）时，第二项波动率选择偏移 $\mathbb{E}[\overline{\sigma^2}_{EP}] - \mathbb{E}[\sigma^2] < 0$，使 $-\frac{1}{T}(\cdot) > 0$ 为正！何时该负波动率选择项能压过第一项的方差压缩（取决于 $T$ 与相关强度）尚缺闭式充分必要条件（在工作包 C 中按参数网格系统扫描检验）。
3. **开放问题 O1（非高斯重尾冲击 $\varepsilon_{i,t} \sim \text{Student-}t_\nu$ 下的独立性破缺）**：
   由 Bernstein 定理，仅当冲击 $\varepsilon_{i,t}$ 为高斯分布时，和 $S_i$ 与中心化残差 $\boldsymbol{\eta}_i$ 才相互独立。对 Student-$t_\nu$（$\nu = 3, 5$）等重尾冲击，大值 $S_i$ 可能由单期极端跳变引起（subexponential single-big-jump 原理），使 $\boldsymbol{\eta}_i$ 与 $S_i$ 非独立；其对 $\mathbb{E}[D_{\text{L-MOM}}]$ 的精确影响由工作包 C 压力测试量化。
4. **开放问题 O2（共同市场因子 $R_{i,t} = \mu_i + \beta_i F_t + \varepsilon_{i,t}$ 且 $\beta_i$ 异质时的交互偏差）**：
   若 $\beta_i \equiv \beta$ 跨资产相同，则共同因子 $F_t$ 在任意时刻的截面排序与池内去均值（$R_{i,t} - \bar{R}_{t,U}$）以及全期选池排序（$S_i - S_j$）中**精确完全抵消**（已证：同 $\beta$ 共同因子对 $G_s$ 与 $D_s$ 影响精确为零！）；但当 $\beta_i$ 跨资产异质时，全期市场累计收益 $\sum_t F_t$ 的正负会令 Top-$K$ 偏好高 $\beta_i$（牛市路径）或低 $\beta_i$（熊市路径），产生路径依赖的因子择时交互偏差——解析条件待未来研究，本轮在工作包 C 压力测试与工作包 D 真实行业数据中定量评估。
