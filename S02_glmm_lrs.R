
# reset environment
rm(list=ls(all.names=T))

# 必要なライブラリの読み込み
library(tidyverse)
library(glmmTMB)
library(patchwork)

# plot setting
theme_set(
  theme_bw() +
    theme(
      title = element_text(size = 14, face = "bold"),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 12),
      strip.text = element_text(size = 14, face = "bold"),
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 10),
      legend.position = "right",
      plot.caption = element_text(size = 10)
    )
)

# 1. データの読み込み (ユーザーの環境に合わせてファイル名を変更してください)
# pedigree_df: id, dam, sire の3列
# life_history_df: id, Tactics, Cohort, Treatment 等の列
pedigree_df <- read.csv("input/Sequoia_Pedigree_bcftools.txt", sep = "\t")
lh_df <- read.csv("input/rawdata_filtered.csv")

load("input/Script02_k3.RData") # growth tactics data, object name: data2

pedigree_df <- pedigree_df %>%
    mutate(across(c(id, dam, sire), ~str_remove(., "^[sS]")))

growth <- data2 %>%
  mutate(growth = case_when(ocluster_rename == 1 ~ "Fast",
                            ocluster_rename == 2 ~ "Medium",
                            ocluster_rename == 3 ~ "Slow"))

# -------------------------------------------------------------------------
# 2. 家系図データからLRS（生涯繁殖成功度）を算出
# -------------------------------------------------------------------------

# 母親(dam)としての成功数をカウント
maternal_success <- pedigree_df %>%
  filter(!is.na(dam)) %>%
  group_by(dam) %>%
  summarise(LRS_m = n()) %>%
  rename(fin = dam)

# 父親(sire)としての成功数をカウント
paternal_success <- pedigree_df %>%
  filter(!is.na(sire)) %>%
  group_by(sire) %>%
  summarise(LRS_p = n()) %>%
  rename(fin = sire)

# 3. 生活史データとLRSを統合
# 全ての個体(lh_df)に対し、親としてのカウントを結合し、NAは0（子なし）とする
analysis_df <- lh_df %>%
left_join(growth, by = "id") %>%
  left_join(maternal_success, by = "fin") %>%
  left_join(paternal_success, by = "fin") %>%
  mutate(
    # 雌雄不明の場合も考慮し、母親分と父親分の合計をLRSとする
    # (通常、個体の性別が決まっていれば片方は必ずNAか0になります)
    LRS = coalesce(LRS_m, 0) + coalesce(LRS_p, 0)
  ) %>%
  # 不要な中間列を削除し、因子型を適切に設定
  select(-LRS_m, -LRS_p) %>%
  mutate(
    Tactics = as.factor(growth),
    Cohort = as.factor(cohort),
    Treatment = as.factor(treatment)
  ) %>%
  distinct(id, .keep_all = TRUE)

# データ内容の確認
print(head(analysis_df))
summary(analysis_df$LRS) # 0が多いことを確認

# -------------------------------------------------------------------------
# 4. データの可視化
# -------------------------------------------------------------------------

# use only 2016 cohort
analysis_df_sub <- analysis_df %>%
  filter(!is.na(Tactics)) %>%
  filter(cohort == 2016)
table(analysis_df_sub$growth, analysis_df_sub$treatment)

# --- A. ヒストグラム (全体の歪みを確認) ---
p1 <- ggplot(analysis_df_sub, aes(x = LRS)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  theme_classic() +
  labs(title = "Distribution of Individual LRS",
       x = "Number of Offspring (LRS)", y = "Count of Individuals")

# --- B. ジッター付き箱ひげ図 (戦術ごとの個体変異) ---
p2 <- ggplot(analysis_df_sub, aes(x = Tactics, y = LRS, fill = Tactics)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) + # 外れ値はJitterで描くのでNAに
  geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
  theme_classic() +
  scale_fill_viridis_d() +
  labs(title = "LRS by Life-History Tactics",
       x = "Tactics", y = "LRS")

# --- C. 累積繁殖成功度 (個体間の不平等性) ---
df_sorted <- analysis_df_sub %>%
  arrange(desc(LRS)) %>%
  mutate(cum_lrs = cumsum(LRS) / sum(LRS),
         rank_pct = row_number() / n())

p3 <- ggplot(df_sorted, aes(x = rank_pct, y = cum_lrs)) +
  geom_line(linewidth = 1, color = "darkred") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") + # 全員等しい場合の線
  theme_classic() +
  labs(title = "Cumulative Success Plot",
       x = "Proportion of Individuals (Ranked)", 
       y = "Proportion of Total Offspring")

# グラフを並べて表示
combined_plot <- (p1 | p2) / p3

# --- PNG形式で保存 ---
ggsave(
  filename = "result/Plot_InitialCheckLRS.png", # 保存ファイル名
  plot = combined_plot,                # 保存するオブジェクト
  width = 8,                          # 横幅（インチ）
  height = 6,                          # 縦幅（インチ）
  dpi = 300,                           # 解像度（300以上が出版クオリティ）
  units = "in"                         # 単位（"in", "cm", "mm"）
)

# -------------------------------------------------------------------------
# 5. ゼロ過剰負の二項分布を用いたGLMM (glmmTMB)
# -------------------------------------------------------------------------

# モデルの構築
# family = nbinom2: 負の二項分布（過分散に対応）
# ziformula = ~1: 全ての個体に共通のゼロ過剰確率を想定
# (もし戦術によって「そもそも繁殖に参加できない確率」が違うなら ziformula = ~Tactics)

fit_lrs <- glmmTMB(
  LRS ~ Tactics * Treatment + (1 | Cohort),
  data = analysis_df_sub,
  family = nbinom2,
  ziformula = ~1
)

# 結果の表示
summary(fit_lrs)

# -------------------------------------------------------------------------
# 6. モデルの診断と可視化（オプション）
# -------------------------------------------------------------------------
# 残差のチェック (DHARMaパッケージを推奨)
library(DHARMa)
plot(simulateResiduals(fit_lrs))

# 戦術ごとの期待値（LRS）のプロット
library(ggeffects)
g <- plot(predict_response(fit_lrs, c("Treatment", "Tactics")))
# --- PNG形式で保存 ---
ggsave(
  filename = "result/Plot_Result_GLMMTMB.png", # 保存ファイル名
  plot = g,                # 保存するオブジェクト
  width = 6,                          # 横幅（インチ）
  height = 4 ,                          # 縦幅（インチ）
  dpi = 300,                           # 解像度（300以上が出版クオリティ）
  units = "in"                         # 単位（"in", "cm", "mm"）
)
