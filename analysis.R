source("global.R")
library(ggplot2);library(officer);library(rvg)

## 가정 ------------------------------------------------------------------------
d0 <- 0.015                 # 순할인율 = 실질할인율 - 1인당 소득증가율. 민감도 0, 3%
a0 <- 33                    # 혼인 연령 (2025년 평균 초혼연령 남 33.9세, 여 31.6세)
b0 <- 2                     # 혼인 후 출생까지
G  <- 34                    # 세대 간격 (2025년 모의 평균 출산연령 33.8세)
tfr <- 0.80                 # 2025년 합계출산율
hr <- 16698 * 365 / 1e4     # 하루 1시간의 연간 가치, 만원 (2024년 무급 가사노동 시간당 16,698원)
ige <- 0.3                  # 부부 합산 소득 -> 자녀 소득 탄력성 가정. 참고: 부자간 근로소득 추정치 0.22 (Ueda 2013), 약 0.4 (Kim 2017)
gap <- 2                    # 첫째와 둘째의 간격
U  <- 1e4                   # 1 WAR = 1억원 = 10,000만원

L <- out$Lx_T / 1e5                                       # 출생아 기준 생존
q <- out[age >= a0]                                       # 33세 평균인의 남은 생애
yr <- q$age - a0

# 사망률에 th 를 곱했을 때 33세의 연령별 생존년수. th = 1 이면 생명표 그대로
surv <- function(th) {
  l <- q$lx_T
  qx <- pmin(1, (1 - c(l[-1] / l[-length(l)], 0)) * th)
  s <- cumprod(c(1, 1 - qx[-length(qx)]))
  py <- (s + c(s[-1], 0)) / 2
  py[length(py)] <- s[length(s)] * q[.N, ex_T]            # 100세 이상은 남은 기대여명을 한 번에 반영
  py
}
th_life <- function(gain) if (gain == 0) 1 else uniroot(function(x) sum(surv(x)) - sum(surv(1)) - gain, c(.3, 2))$root


## 1. 한 사람의 평생 장부 (억원) -------------------------------------------------
flow <- varlist$Flow
ledger <- lapply(c(0, d0, .03), function(d) {
  dl <- 1 / (1 + d)
  rbind(
    data.table(person = "33세 평균인", out[age >= a0, lapply(.SD, function(x) sum(dl^yr * surv(1) * x) / U), .SDcols = flow]),
    data.table(person = "신생아", out[, lapply(.SD, function(x) sum(dl^age * L * x) / U), .SDcols = flow])
  )[, d := d]
}) %>% rbindlist
ledger[, kappa_star := net_prod / c_live]                 # 순기여가 0이 되는 생활비 차감 비율
print(ledger[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])


## 2. 단위당 WAR ----------------------------------------------------------------
weights <- lapply(c(0, d0, .03), function(nd) {
  dl <- 1 / (1 + nd)
  z <- ledger[person == "신생아" & d == nd]
  rho <- .5 * tfr * out[age == G, lx_T] / 1e5 * dl^G      # 자녀 1명에 딸린 손자녀 몫 (가중치 1/2)
  w60 <- (dl^yr * surv(1))[q$age < 60]
  dS <- dl^yr * (surv(th_life(1)) - surv(1))
  same <- c(1, 1000 * sum(w60) / U, hr * sum(dl^yr * surv(1)) / U, hr * sum((dl^yr * surv(1))[yr >= b0 & yr < b0 + 12]) / U,
            .1 * dl^b0 * sum((dl^out$age * L * out$y)[out$age >= 19]) / U)      # 생활비 처리와 무관한 항목
  data.table(
    d = nd, rho,
    item = c("자산 1억원", "세후 소득 연 1,000만원, 60세 전까지", "가사 하루 1시간, 평생", "육아 하루 1시간, 자녀 12세 전까지", "자녀의 세후 소득 10%",
             "기대여명 1년", "자녀 1명", "자녀 1명에 딸린 손자녀", "자녀 1명, 부모가 여가를 줄여 직접 돌봄"),
    # 자녀 1명: 늘어난 돌봄을 대체임금으로 계산해 모두 비용으로 봄. 부모가 여가를 줄여 직접 돌보면 부모의 h 가 아이 돌봄만큼 늘어 상쇄
    prod = c(same, sum(dS * q$net_prod) / U, dl^b0 * z$net_prod, dl^b0 * rho * z$net_prod, dl^b0 * (z$net_prod + z$e_minor)),
    left = c(same, sum(dS * q$net_left) / U, dl^b0 * z$net_left, dl^b0 * rho * z$net_left, dl^b0 * (z$net_left + z$e_minor))
  )
}) %>% rbindlist
print(dcast(weights, item ~ d, value.var = c("prod", "left"))[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)][match(unique(weights$item), item)])
# 증손자녀 이후: 같은 조건이 이어지면 1 + rho + rho^2 + ... = 1 / (1 - rho). 손자녀에서 끊어 빠진 값 (생산 기준)
rest <- weights[item == "자녀 1명", .(d, rho, cover = 1 - rho^2, omitted = prod * (1 / (1 - rho) - 1 - rho))]
print(rest[, lapply(.SD, round, 3)])
# 아이 돌봄의 공급과 수요 (만원/년): 출산 시점 나이의 평균인 두 명이 만드는 값과 신생아가 받는 값. 평균에는 자녀가 없는 사람도 포함
care_gap <- c(parents = 2 * a[age == a0 + b0, hp_minor / 10], child = a[age == 0, e_minor])
print(round(care_gap, 1))

# 나이별 부호 경계
print(out[age %in% c(21, 22, 29, 30, 59, 60, 70, 80, 85), .(age, net_prod = round(net_prod), net_left = round(net_left), kappa_star = round(net_prod / c_live, 2))])


## 3. 후보 A, B 성적표 (Shapley) --------------------------------------------------
# 요인: 자산(만원), 소득(만원/년, 60세 전까지), 가사(시간/일, 평생), 육아(시간/일, 막내 12세 전까지), 기대여명(년), 자녀 수, 자녀 소득 배율
ybar <- mean(q[age < 60, y])
qk <- function(dy) exp(ige * log((2 * ybar + dy) / (2 * ybar)))    # 부부 합산 소득 -> 자녀 소득
cand <- list(
  R  = c(asset = 0,    inc = 0,    house = 0,    care = 0,  life = 0, kid = 1, kidinc = 1),
  A  = c(asset = 5000, inc = 2000, house = -0.5, care = -0.5, life = 0, kid = 1, kidinc = qk(2000)),
  B  = c(asset = 0,    inc = -500, house = 0.5,  care = 1,  life = 2, kid = 1, kidinc = qk(-500)),
  B2 = c(asset = 0,    inc = -500, house = 0.5,  care = 1,  life = 2, kid = 2, kidinc = qk(-500))
)
stopifnot(q[yr >= b0 & yr < b0 + 12, min(h_care)] + cand$A[["care"]] * hr > 0, q[, min(h_house)] + cand$A[["house"]] * hr > 0)   # 평균에서 뺀 시간이 음수가 되지 않는지
S_tab <- lapply(c("0" = 0, "2" = 2), function(g) surv(th_life(g)))     # 기대여명 +0년, +2년일 때의 생존
rho_tab <- weights[, rho[1], by = d][, setNames(V1, d)]

V <- function(x, kappa, nd = d0) {                         # 기준 배우자와 달라지는 부분만 계산해도 차액은 같음
  dl <- 1 / (1 + nd)
  rho <- rho_tab[[as.character(nd)]]
  S <- S_tab[[as.character(x[["life"]])]]
  birth <- b0 + gap * (seq_len(x[["kid"]]) - 1)
  kid_z <- sum(dl^out$age * L * (out$net_prod - kappa * out$c_live)) * (1 + rho) +
    (x[["kidinc"]] - 1) * sum((dl^out$age * L * out$y)[out$age >= 19])
  x[["asset"]] +
    sum(dl^yr * S * (q$net_prod - kappa * q$c_live + x[["inc"]] * (q$age < 60) + x[["house"]] * hr +
                       x[["care"]] * hr * (yr >= b0 & yr < max(birth) + 12))) +
    sum(dl^birth) * kid_z
}

fct <- names(cand$R); n <- length(fct)
sub <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), n)))    # 128가지 조합
shap <- lapply(c(0, 1), function(k) {
  lapply(c("A", "B", "B2"), function(j) {
    v <- apply(sub, 1, function(s) V(ifelse(s, cand[[j]], cand$R) %>% setNames(fct), k))
    phi <- sapply(1:n, function(m) {
      i0 <- which(!sub[, m]); i1 <- i0 + 2^(m - 1); s <- rowSums(sub[i0, ])
      sum(factorial(s) * factorial(n - 1 - s) / factorial(n) * (v[i1] - v[i0]))
    })
    stopifnot(abs(sum(phi) - (V(cand[[j]], k) - V(cand$R, k))) < 1e-6)
    data.table(kappa = k, cand = j, item = c(fct, "total"), war = c(phi, sum(phi)) / U)
  }) %>% rbindlist
}) %>% rbindlist
print(dcast(shap, item ~ kappa + cand, value.var = "war")[match(c(fct, "total"), item)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
# 할인율과 생활비 차감 비율에 따른 총점. A 와 B2 의 순위가 바뀌는 kappa
rank_tab <- CJ(nd = c(0, d0, .03), kappa = c(0, 1))
for (j in c("A", "B", "B2")) rank_tab[, (j) := mapply(function(n, k) (V(cand[[j]], k, n) - V(cand$R, k, n)) / U, nd, kappa)]
rank_tab[, flip := (B2 - A)[1] / ((B2 - A)[1] - (B2 - A)[2]), by = nd]
# B2h: 둘째에게 늘어난 돌봄을 부모가 여가를 줄여 모두 직접 맡는 경우. 부모의 h 가 그만큼 늘어남
rank_tab[, B2h := B2 + sapply(nd, function(n) (1 + n)^-(b0 + gap) * sum((1 + n)^-out$age * L * out$e_minor) / U)]
print(rank_tab[, lapply(.SD, round, 3)])

# 소득탄력성 가정에 따른 총점
ige_tab <- lapply(c(0, .22, .3, .4), function(g) {
  war <- function(j, dy) (V(replace(cand[[j]], "kidinc", ((2 * ybar + dy) / (2 * ybar))^g), 0) - V(cand$R, 0)) / U
  data.table(ige = g, A = war("A", 2000), B = war("B", -500), B2 = war("B2", -500))
}) %>% rbindlist
print(ige_tab[, lapply(.SD, round, 2)])

# 단위당 값을 곱해 더한 점수 (야구의 linear weights 방식)
lw <- weights[d == d0, setNames(prod, item)]
lin <- sapply(cand[c("A", "B")], function(x) sum(c(x["asset"] / U, x["inc"] / 1000, x["house"], x["care"], (x["kidinc"] - 1) * 10, x["life"]) * lw[1:6]))
print(round(lin, 2))
cat("자녀 소득 배율 A, B:", round(c(qk(2000), qk(-500)), 3), " 기준 세후소득(33-59세 평균, 만원):", round(ybar), "\n")

# 두 사람 조건이 곱해지는 크기 D: 부부와 후보 소득이 각각 평균 +-50%일 때 자녀 소득 경로에서 생기는 교차항
dl <- 1 / (1 + d0)
rho <- weights[d == d0, rho[1]]
D <- (qk(ybar) + qk(-ybar) - 2 * qk(0)) * dl^b0 * sum((dl^out$age * L * out$y)[out$age >= 19]) / U
cat("소득 교차항 D (WAR):", round(D, 2), "\n")


## 4. v0.3 점검: 60년에서 끊을 때 손자녀 -------------------------------------------
gk <- out[age < 60 - (b0 + G)]                             # 혼인 후 36년에 태어나 60년 시점까지
cat("60년 시점 손자녀 나이", nrow(gk), "세, 누적 순기여(억원, 할인 전) 생산", round(sum(gk$net_prod) / U, 1), " 잔액", round(sum(gk$net_left) / U, 1), "\n")

# 이중 집계 금액 (억원): 같은 돈이 두 항목에 전액 들어갔을 때 부풀려지는 크기
dbl <- data.table(
  item = c("추가 소득(연 2,000만원)을 모두 저축한 잔액까지 더함", "3년 휴직한 평균인의 잠재소득까지 더함", "자녀에게 들어간 교육비와 돌봄을 빼지 않음", "손자녀를 양가에서 모두 1로 계산"),
  amt = c(sum((dl^yr * surv(1) * cand$A[["inc"]])[q$age < 60]), sum((dl^yr * surv(1) * q$y)[yr %in% (b0 + 0:2)]),
          dl^b0 * sum(dl^out$age * L * (out$e_edu + out$e_minor + out$e_adult)), rho * dl^b0 * sum(dl^out$age * L * out$net_prod)) / U
)
print(dbl[, amt := round(amt, 2)])


## 5. 장부 검산 -----------------------------------------------------------------
set.seed(20261231)
# 5-1. 한 가족(부부, 자녀 2명, 손자녀 1명) 60년: 매년 임의의 생산, 지출, 가족 내 이전. 수익률 = 할인율 2%
TT <- 60; r <- .02; P <- 5
born <- c(0, 0, 2, 4, 36); om <- c(1, 1, 1, 1, .5); cs <- 3000                # 태어나는 해, 세대 가중치, 기준 생활비
on <- outer(0:(TT - 1), born, ">=") * 1
fl <- lapply(c(y = 5000, h = 1000, e = 800, x = cs), function(m) matrix(runif(TT * P, 0, 2 * m), TT, P) * on)    # x 는 실제 생활비
need <- fl$e + fl$x
home <- need * rowSums(fl$h) / rowSums(need)                                  # 가족이 만든 서비스를 필요한 양에 비례해 나눠 씀
stopifnot(all(home <= need))                                                  # 시장에서 사는 양은 음수가 아님
gift <- matrix(rnorm(TT * P, 0, 3000), TT, P) * on
gift <- gift - on * rowSums(gift) / rowSums(on)                               # 가족 내 이전, 합 0
w <- c(20000, 10000, 0, 0, 0); w0 <- sum(w)
for (t in 1:TT) w <- (1 + r) * (w + fl$y[t, ] + gift[t, ] - (need[t, ] - home[t, ]))
pv <- function(x) colSums((1 + r)^-(0:(TT - 1)) * x)                          # 사람별 현재가치
wT <- sum(w) * (1 + r)^-TT
V1 <- w0 + sum(pv(fl$y + fl$h - fl$e - fl$x))
cat("5-1. 마지막 순자산의 현재가치", round(wT, 4), "= V(가중치 1, 실제 생활비, kappa 1)", round(V1, 4), "\n")
# 두 명제를 잇는 식: V(손자녀 1/2, 기준 생활비) = 순자산 + (실제 생활비 - kappa * 기준 생활비) - 다른 집안에 배정한 몫
bridge <- lapply(0:1, function(k) {
  net <- pv(fl$y + fl$h - fl$e - k * cs * on)
  data.table(kappa = k, V = w0 + sum(om * net), bridge = wT + sum(pv(fl$x - k * cs * on)) - sum((1 - om) * net))
}) %>% rbindlist
print(bridge)
stopifnot(abs(wT - V1) < 1e-6, bridge[, max(abs(V - bridge))] < 1e-6)

# 5-2. 3세대 인구: 가족별 V 를 구해 더한 값이 인구 전체의 부와 같은지
#      만든 사람 기준(손자녀 1/2)과 보유자 기준(v0.3, 손자녀 1)을 비교. gift 는 부모(p1)가 손자녀에게 준 돈
n0 <- 20000
g0 <- data.table(fam = 1:n0, own = rlnorm(n0, 9.5, 1) + rnorm(n0, 60000, 20000), k = rpois(n0, 1.6))
g1 <- g0[rep(1:.N, k), .(fam)][, `:=`(id = .I, z = rnorm(.N, 50000, 20000))]
mate <- g1[sample(.N)][1:(2 * (.N %/% 2))] %>% .[, cp := rep(1:(.N / 2), 2)] %>% merge(., ., by = "cp") %>% .[id.x < id.y & fam.x != fam.y]
g2 <- mate[rep(1:.N, rpois(.N, 1.2)), .(f1 = fam.x, f2 = fam.y, p1 = id.x)][, z := rnorm(.N, 50000, 20000)]
total <- g0[, sum(own)] + g1[, sum(z)] + g2[, sum(z)]
chk <- lapply(c(0, 20000), function(gmax) {
  g2[, gift := runif(.N, 0, gmax)]
  h1 <- merge(g1, g2[, .(out = sum(gift)), by = .(id = p1)], by = "id", all.x = T)[is.na(out), out := 0]
  gg <- rbind(g2[, .(fam = f1, z, gift)], g2[, .(fam = f2, z, gift)])
  fam <- g0[, .(fam, own)] %>%
    merge(h1[, .(k_made = sum(z), k_hold = sum(z - out)), by = fam], by = "fam", all.x = T) %>%
    merge(gg[, .(g_made = sum(z) / 2, g_hold = sum(z + gift)), by = fam], by = "fam", all.x = T)
  setnafill(fam, fill = 0)
  data.table(gift_max = gmax, origin = fam[, sum(own + k_made + g_made)] / total, holder = fam[, sum(own + k_hold + g_hold)] / total)
}) %>% rbindlist
cat("5-2. 가족별 V 의 합 / 인구 전체의 부 (origin = 만든 사람 기준, holder = 보유자 기준)\n"); print(chk[, lapply(.SD, round, 4)])


# 5-3. 세후 소득 정의: 가계 예산식(민간소비 = 세후 소득 + 민간이전 + 민간자산재배분)과 맞는지, 공공자산재배분을 뺀 정의로 바꾸면 자녀 1명의 값이 어떻게 되는지
cat("5-3. 예산식 잔차 최대 (만원)", round(max(abs(a[, cp / 10 - (y + (tp + abr_p) / 10)])), 1), " 공공자산재배분을 빼면", round(max(abs(a[, cp / 10 - (y - abr_g / 10 + (tp + abr_p) / 10)])), 1), "\n")
alt <- weights[d == d0 & item == "자녀 1명", c(prod, left)] - dl^b0 * sum(dl^a$age * L * a$abr_g / 10) / U
cat("     공공자산재배분을 뺀 정의의 자녀 1명 (생산, 잔액)", round(alt, 2), "\n")


## 6. 그림 ----------------------------------------------------------------------
fig <- melt(out, id.vars = "age", measure.vars = c("net_prod", "net_left"))[age <= 85]
fig[, variable := factor(variable, c("net_prod", "net_left"), c("생산 기준: 생활비를 빼지 않음", "잔액 기준: 생활비를 뺌"))]
lab <- data.table(age = 66, value = c(3500, -1500), variable = levels(fig$variable))
plot_list <- list(
  net_by_age = ggplot(fig, aes(age, value, color = variable)) +
    geom_hline(yintercept = 0, linewidth = .4, color = "grey30") +
    geom_line(linewidth = .9) +
    geom_text(data = lab, aes(label = sub(":.*", "", variable)), color = "#333333", size = 4.2, family = "NanumGothic") +
    scale_color_manual(NULL, values = c("#257DE0", "#F47230")) +
    scale_x_continuous("나이 (세)", breaks = seq(0, 80, 10), expand = expansion(c(.01, .02))) +
    scale_y_continuous("1인당 연간 순기여 (만원)", labels = function(x) sub("-", "\u2212", scales::comma(x)), breaks = seq(-5000, 5000, 1000)) +
    theme_classic(base_size = 14, base_family = "NanumGothic") +
    theme(legend.position = "top", aspect.ratio = .55, axis.line.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid.major.y = element_line(color = "grey92"))
)
ppt <- read_pptx()
for (nm in names(plot_list)) {
  ppt <- add_slide(ppt, layout = "Blank", master = "Office Theme") %>% ph_with(dml(ggobj = plot_list[[nm]]), location = ph_location_fullsize())
}
print(ppt, target = "Marriage_WAR_figure_v04.pptx")
