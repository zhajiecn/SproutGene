# 符号与字母代码

## 坐标和链

界面坐标为 1-based 闭区间，内部核心为 0-based 半开区间。界面 1–10 表示 10 个碱基；跨原点由环状拓扑决定。箭头表示特征链方向；5′→3′ 是序列书写方向。反向互补是倒序后 A↔T、C↔G（RNA 为 A↔U）。

bp：双链 DNA 碱基对；nt：核苷酸数；GC%：G/C 所占比例；CDS：编码区；promoter：启动子；misc_feature：其他注释；Tm：给定条件的熔解温度；smFISH：单分子荧光原位杂交；†：长片段经验 Tm；*：翻译终止；X：不能确定的氨基酸。

## IUPAC 核酸字母

| 字母 | 碱基集合 |
|---|---|
| A / C / G / T / U | 腺嘌呤 / 胞嘧啶 / 鸟嘌呤 / 胸腺嘧啶 / 尿嘧啶 |
| R / Y | A,G / C,T |
| S / W | C,G / A,T |
| K / M | G,T / A,C |
| B / D / H / V | C,G,T / A,G,T / A,C,T / A,C,G |
| N | A,C,G,T |

这是字母含义说明，不代表所有功能都接受歧义字母：精确检索和 DNA Tm 仅接受 A/T/C/G；FISH 靶标可保留 IUPAC，含歧义的候选窗口被排除。

## 氨基酸与遗传密码

常用单字母：A Ala，C Cys，D Asp，E Glu，F Phe，G Gly，H His，I Ile，K Lys，L Leu，M Met，N Asn，P Pro，Q Gln，R Arg，S Ser，T Thr，V Val，W Trp，Y Tyr。

翻译界面可选择 Biopython 提供的遗传密码表；完整 CDS 优先采用注释 transl_table。不同密码表的终止和起始含义不同，不能一律按标准表解释。
