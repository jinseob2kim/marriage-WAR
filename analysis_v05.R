# 0.5판: 남편 WAR와 아내 WAR. 결혼할 사람(나)의 입장에서 배우자 후보를 평가하는 점수
#   B(후보) = 돈   [자산 + 함께 사는 해마다 (공동생활에 쓰는 소득 - 늘어나는 생활비 + 내 소득의 변화) - 자녀에게 쓰는 돈]
#           + 시간 [함께 사는 해마다 (맡는 가사 - 늘어나는 가사 + 맡는 육아) - 자녀에게 쓰는 시간] x 내 한 시간의 값
#           + 후손 [자녀 수 x 자녀 1명이 평생 만드는 값]
#   WAR = (B(후보) - B(대체배우자)) / 1억원.  내가 여자이면 남편 WAR, 남자이면 아내 WAR
source("global.R")
library(ggplot2);library(officer);library(rvg)

## 가정 ------------------------------------------------------------------------
d0 <- 0.015                 # 순할인율 = 실질할인율 - 1인당 소득증가율. 민감도 0, 3%
U  <- 1e4                   # WAR 1 = 1억원 = 10,000만원
p0 <- 16698                 # 한 시간의 값(원): 2024년 무급 가사노동 시간당 평가액. 맞춤 점수에서는 내가 적은 값
hr <- p0 * 365 / 1e4        # 하루 1시간을 1년 동안 했을 때의 값(만원)
ret <- 60                   # 소득 차이를 적용하는 나이 한도. 이후 소득(연금 등)은 나이별 평균
half <- 0.5                 # 배우자와 살면서 늘어나는 생활비와 가사 = 1인당 평균의 절반 (소비 단위: 첫 성인 1, 추가 성인 0.5 를 참고한 가정)
need <- 3.5                 # 우리 집에 필요한 가사(하루 시간). 이보다 많이 해도 더 세지 않음
b0 <- 2                     # 혼인 후 출생까지
G <- 34; tfr <- 0.80        # 세대 간격, 합계출산율 (손자녀 몫)
ige <- 0.3; inc0 <- 7500    # 자녀 소득 = 평균 x (부부의 세후 소득 / 7,500만원)^0.3. 기준 소득은 대체배우자를 바꾸어도 고정

# 기준 남편, 기준 아내 (예시값): 2025년 평균 초혼연령(33.9, 31.6세), 2024년 평균 월급(442만, 289만원), 2024년 국민시간이전계정의 40세 전후 무급노동을 참고해 반올림
# drop = 출산 뒤 줄어드는 배우자의 세후 소득(만원/년), house = 맡는 가사(하루 시간), care = 자녀에게 필요한 돌봄 중 맡는 비율, kidinc = 자녀 소득 배율
# 실제로 쓸 때는 결혼정보회사 회원의 수준으로 바꿈
std <- list(
  M = c(age = 34, asset = 10000, inc = 4500, drop = 0, house = 1.0, care = .3, life = 0, kidinc = 1),
  F = c(age = 32, asset = 10000, inc = 3000, drop = 0, house = 2.5, care = .7, life = 0, kidinc = 1)
)
me <- c(M = "F", F = "M")   # 남편(M)을 평가하는 사람은 여자, 아내(F)를 평가하는 사람은 남자


## 1. 두 사람이 모두 살아 함께 사는 확률 -----------------------------------------------
n <- 0:80                                                  # 혼인 후 햇수
surv <- function(s, gain = 0, age = std[[s]][["age"]]) {   # 혼인 나이부터의 연간 생존. gain = 늘어난 기대여명(년), 모든 나이의 사망률을 같은 비율로 낮춤
  l <- out[[paste0("lx_", s)]][(age + 1):101]
  f <- function(th) { x <- cumprod(c(1, 1 - pmin(1, (1 - l[-1] / l[-length(l)]) * th))); (x + c(x[-1], 0)) / 2 }
  py <- if (gain == 0) f(1) else f(uniroot(function(th) sum(f(th)) - sum(f(1)) - gain, c(.2, 3), tol = 1e-10)$root)
  c(py, rep(0, length(n) - length(py)))
}
together <- data.table(who = c("기준 부부", "남편 기대여명 +1년", "아내 기대여명 +1년"), years = c(sum(surv("M") * surv("F")), sum(surv("M", 1) * surv("F")), sum(surv("M") * surv("F", 1))))
together[, gain := years - years[1]]
print(together[, .(who, years = round(years, 2), gain = round(gain, 2))])


## 2. 자녀 1명의 장부 (혼인 시점 현재가치, 만원) -----------------------------------
L <- out$Lx_T / 1e5
carey <- c(rep(0, b0), L * out$kid_care)[n + 1]             # 혼인 n년째에 자녀 1명에게 필요한 돌봄 (자녀의 생존율 반영)
kid <- function(d = d0, m = 1) {                            # m = 자녀 소득 배율. make 에는 손자녀의 (만드는 값 - 들어가는 값) 절반을 포함
  z <- (1 + d)^-(out$age + b0) * L
  rho <- .5 * tfr * out[age == G, lx_T] / 1e5 * (1 + d)^-G
  c(money = sum(z * out$kid_money), time = sum(z * out$kid_time), own = sum(z * out$kid_make) + (m - 1) * sum((z * out$y)[out$age >= 19]), grand = rho * sum(z * (out$kid_make - out$kid_money - out$kid_time)))
}
kid_tab <- lapply(c(0, d0, .03), function(d) {
  z <- (1 + d)^-(out$age + b0) * L / U
  data.table(d, t(kid(d) / U), edu = sum((z * out$e_edu)[out$age < 30]), care = sum(z * out$kid_care))
}) %>% rbindlist %>% .[, `:=`(net = own - money - time, net_gk = own + grand - money - time)]
print(kid_tab[, lapply(.SD, round, 3)])                     # net_gk: 돌봄을 모두 내가 맡을 때 자녀 1명의 (만드는 값 - 들어가는 값)
cat("자녀에게 필요한 돌봄(12세 전 평균, 하루 시간):", round(out[age < 12, mean(e_minor)] / hr, 2), "\n")
add_house <- range(half * out$e_house[out$age >= 32] / hr)
cat("배우자와 살면서 늘어나는 가사(하루 시간):", round(add_house, 2), "\n")


## 3. 배우자의 순기여 B: 혼자 살 때와 비교해 나에게 더해지는 값 (만원) ----------------------------
# s = 배우자의 성별, x = 배우자의 조건, p = 내 한 시간의 값(원), keep = 이 배우자와 살 때 출산 뒤 내 소득의 변화(만원/년), N = 자녀 수, myage = 내 나이
B <- function(s, x, d = d0, p = p0, keep = 0, N = 1, myage = std[[me[[s]]]][["age"]], part = FALSE) {
  ag <- x[["age"]] + n; i <- pmin(ag, 100) + 1             # 배우자의 나이
  born <- N > 0 & n >= b0
  w <- (1 + d)^-n * surv(s, x[["life"]], x[["age"]]) * surv(me[[s]], age = myage)
  y <- fifelse(ag < ret, x[["inc"]] - x[["drop"]] * born, out$y[i])
  k <- kid(d, x[["kidinc"]])
  money <- x[["asset"]] + sum(w * (y - half * out$c_money[i] + keep * (born & myage + n < ret))) - N * k[["money"]]
  time  <- p / p0 * (sum(w * (hr * min(x[["house"]], need) - half * out$e_house[i] + N * min(x[["care"]], 1) * carey)) - N * k[["time"]])
  desc  <- N * (k[["own"]] + k[["grand"]])
  if (part) c(money = money, time = time, desc = desc) else money + time + desc
}
mk <- function(s, ..., mine = std[[me[[s]]]][["inc"]]) { x <- std[[s]]; v <- c(...); x[names(v)] <- v; x[["kidinc"]] <- ((mine + x[["inc"]]) / inc0)^ige; x }   # mine = 내 소득
WAR <- function(s, x, ...) (B(s, x, ...) - B(s, std[[s]], ...)) / U

base <- CJ(s = c("M", "F"), N = c(1, 0), sorted = FALSE) %>% .[, as.list(B(s, std[[s]], N = N, part = TRUE) / U), by = .(s, N)] %>% .[, `:=`(own = money + time, total = money + time + desc)]
print(base[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])   # own = 돈과 시간의 소계 (억원)


## 4. 단위당 점수 ----------------------------------------------------------------
per1 <- c(asset = 1e4, inc = 1000, house = 1, care = .1, life = 1, kidinc = .1)
w1 <- lapply(c(0, d0, .03), function(dd) lapply(c("M", "F"), function(s) {
  data.table(d = dd, s, item = c(names(per1), "keep", "kid"),
             war = c(sapply(names(per1), function(v) WAR(s, replace(std[[s]], v, std[[s]][[v]] + per1[[v]]), d = dd)), (B(s, std[[s]], dd, keep = 1000) - B(s, std[[s]], dd)) / U, (B(s, std[[s]], dd) - B(s, std[[s]], dd, N = 0)) / U))
}) %>% rbindlist) %>% rbindlist                             # kid = 기준 배우자와 자녀 1명을 키울 때와 자녀를 두지 않을 때의 차이
print(dcast(w1, item ~ s + d, value.var = "war")[match(c(names(per1), "keep", "kid"), item)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
inc_kid <- sapply(c("M", "F"), function(s) WAR(s, mk(s, inc = std[[s]][["inc"]] + 1000)))
cat("소득 1,000만원에 자녀 소득까지 더한 점수: 남편", round(inc_kid[[1]], 2), " 아내", round(inc_kid[[2]], 2), "\n")
older <- sapply(c("M", "F"), function(s) WAR(s, replace(std[[s]], "age", std[[s]][["age"]] + 1)))      # 나이는 따로 점수를 주지 않고 소득 기간과 공동생활 확률로만 반영
cat("나이만 1세 많을 때: 남편", round(older[[1]], 2), " 아내", round(older[[2]], 2), "\n")


## 5. 후보의 점수 (항목별 Shapley) --------------------------------------------------
cand <- list(
  A = list(s = "M", x = mk("M", asset = 20000, inc = 7000, house = .5, care = .1)),
  B = list(s = "M", x = mk("M", inc = 4000, house = 2, care = .6, life = 2)),
  C = list(s = "F", x = mk("F", asset = 15000, inc = 5000, house = 1.5, care = .4)),
  D = list(s = "F", x = mk("F", inc = 2000, house = 3.5, care = 1))
)
fct <- names(per1); k <- length(fct)
on <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k)))     # 64가지 조합
shap <- lapply(names(cand), function(j) {
  s <- cand[[j]]$s
  v <- apply(on, 1, function(u) B(s, replace(std[[s]], fct, ifelse(u, cand[[j]]$x[fct], std[[s]][fct]))))
  phi <- sapply(1:k, function(m) {
    i0 <- which(!on[, m]); r <- rowSums(on[i0, ])
    sum(factorial(r) * factorial(k - 1 - r) / factorial(k) * (v[i0 + 2^(m - 1)] - v[i0]))
  }) / U
  stopifnot(abs(sum(phi) - WAR(s, cand[[j]]$x)) < 1e-9)
  data.table(who = j, item = c(fct, "own", "total"), war = c(phi, sum(phi[fct != "kidinc"]), sum(phi)))
}) %>% rbindlist
print(dcast(shap, item ~ who, value.var = "war")[match(c(fct, "own", "total"), item)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
sens <- CJ(who = names(cand), dd = c(0, d0, .03))[, war := mapply(function(j, r) WAR(cand[[j]]$s, cand[[j]]$x, d = r), who, dd)]
print(dcast(sens, dd ~ who, value.var = "war")[, lapply(.SD, round, 2)])

# 빠른 계산식(자녀 1명): 기준 배우자와의 차이에 단위당 점수를 곱해 더함 (소득에는 자녀 소득으로 이어지는 몫 포함)
coef <- lapply(c("M", "F"), function(s) data.table(s, asset = 1, inc = inc_kid[[s]], w1[d == d0 & item %in% c("house", "care", "life")][s, on = "s", setNames(as.list(war), item)])) %>% rbindlist
quick <- sapply(cand, function(z) { v <- names(coef)[-1]; sum((z$x[v] - std[[z$s]][v]) / per1[v] * round(unlist(coef[z$s, on = "s", ..v]), 2)) })
print(coef[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)]); print(round(quick, 2))

# 같은 조건의 사람이 남편 후보일 때와 아내 후보일 때 (나이는 각각 기준 나이)
same <- c(asset = 10000, inc = 4500, house = 2.5, care = .7)
same_tab <- lapply(c("M", "F"), function(s) data.table(s, war = WAR(s, mk(s, same)))) %>% rbindlist
print(same_tab[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])


## 6. 맞춤 점수 ------------------------------------------------------------------
# 적은 값: 세후 연 6,000만원(연 2,000시간, 시간당 3만원), 내 한 시간의 값 3만원, 자녀 1명,
#          출산 뒤 내 시급은 육아를 내가 모두 맡으면 20% 떨어지고 배우자가 맡는 비율만큼 덜 떨어짐
mine <- c(inc = 6000, p = 30000, fall = .20)
lose <- function(z) -mine[["inc"]] * mine[["fall"]] * (1 - min(z[["care"]], 1))                                    # 출산 뒤 해마다 달라지는 내 소득(만원)
myq  <- function(z) replace(z, "kidinc", ((mine[["inc"]] + z[["inc"]]) / inc0)^ige)                                # 내 소득을 넣은 자녀 소득 배율
OWN  <- function(j, p = mine[["p"]], d = d0) {
  s <- cand[[j]]$s; x <- myq(cand[[j]]$x); r <- myq(std[[s]])
  (B(s, x, d, p, lose(x)) - B(s, r, d, p, lose(r))) / U
}
own <- lapply(names(cand), function(j) {
  s <- cand[[j]]$s; x <- cand[[j]]$x; p1 <- mine[["p"]]
  v <- c(WAR(s, x), WAR(s, x, p = p1), (B(s, myq(x), p = p1) - B(s, myq(std[[s]]), p = p1)) / U, OWN(j))
  b <- B(s, myq(x), p = p1, keep = lose(x), part = TRUE) / U
  data.table(who = j, common = v[1], time = v[2] - v[1], kidinc = v[3] - v[2], keep = v[4] - v[3], own = v[4], match = v[4] - v[1], sub = b[["money"]] + b[["time"]], alone = sum(b))
}) %>% rbindlist
print(own[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])       # alone = 혼자 살 때와 비교한 값(억원), sub = 그중 돈과 시간

# 다른 조건을 그대로 두고 내 한 시간의 값만 바꾼 점수와 순위가 바뀌는 값
line <- CJ(who = names(cand), p = seq(1e4, 5e4, 1000))[, war := mapply(OWN, who, p)]
flip <- CJ(s = c("M", "F"), dd = c(0, d0, .03), sorted = FALSE)
flip[, p := mapply(function(ss, r) { v <- names(cand)[sapply(cand, function(z) z$s == ss)]; uniroot(function(pp) OWN(v[1], pp, r) - OWN(v[2], pp, r), c(5e3, 2e5), tol = 1e-6)$root }, s, dd)]
print(flip[, .(s, dd, p = round(p))])


## 7. 정의의 검산 -----------------------------------------------------------------
# 7-1. 대체배우자를 바꿔도 후보 사이의 차이는 그대로 (자녀 소득의 기준 inc0 이 대체배우자와 무관하므로 맞춤 점수에서도 성립)
for (j in c("A", "B")) cand[[j]]$b <- B("M", myq(cand[[j]]$x), p = mine[["p"]], keep = lose(cand[[j]]$x))
r2 <- myq(replace(std$M, c("asset", "inc", "house", "care"), c(30000, 6000, 2, .5)))
gap <- function(r) (cand$A$b - B("M", r, p = mine[["p"]], keep = lose(r))) - (cand$B$b - B("M", r, p = mine[["p"]], keep = lose(r)))
stopifnot(abs(gap(myq(std$M)) - gap(r2)) < 1e-6, abs(gap(r2) / U - (OWN("A") - OWN("B"))) < 1e-9)

# 7-2. 공통 남편 WAR + 공통 아내 WAR = 부부가 기준 부부보다 더 만드는 값. V 는 부부의 장부를 한 번에 계산 (늘어나는 생활비와 가사, 자녀에게 쓰는 돈과 시간은 어느 부부나 같아 생략)
#      두 사람이 맡는 가사, 육아의 합이 필요한 시간을 넘으면 넘는 만큼은 값이 없으므로 성립하지 않음 (fit = FALSE)
V <- function(m, f, desc = TRUE) {
  w <- (1 + d0)^-n * surv("M") * surv("F"); am <- std$M[["age"]] + n; af <- std$F[["age"]] + n
  flow <- fifelse(am < ret, m[["inc"]], out$y[pmin(am, 100) + 1]) + fifelse(af < ret, f[["inc"]], out$y[pmin(af, 100) + 1]) +
    hr * min(m[["house"]] + f[["house"]], need) + min(m[["care"]] + f[["care"]], 1) * carey
  m[["asset"]] + f[["asset"]] + sum(w * flow) + kid(d0, if (desc) ((m[["inc"]] + f[["inc"]]) / inc0)^ige else 1)[["own"]]
}
couple <- CJ(h = c("A", "B"), f = c("C", "D"), desc = c(TRUE, FALSE))
couple[, `:=`(
  dV = mapply(function(i, j, ds) (V(cand[[i]]$x, cand[[j]]$x, ds) - V(std$M, std$F, ds)) / U, h, f, desc),
  sum = mapply(function(i, j, ds) { g <- function(x) if (ds) x else replace(x, "kidinc", 1); WAR("M", replace(g(cand[[i]]$x), "life", 0)) + WAR("F", g(cand[[j]]$x)) }, h, f, desc))]
couple[, `:=`(fit = mapply(function(i, j) cand[[i]]$x[["house"]] + cand[[j]]$x[["house"]] <= need & cand[[i]]$x[["care"]] + cand[[j]]$x[["care"]] <= 1, h, f), diff = dV - sum)]
#      fit = TRUE 에서 남는 차이는 자녀 소득이 두 사람 소득의 합에 달려 있어 생김. 자녀 소득을 빼면(desc = FALSE) 0
print(couple[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
stopifnot(couple[fit == TRUE & desc == FALSE, .N > 0 && all(abs(diff) < 1e-9)])

# 7-3. 기준 부부에서 아내가 하던 가사 1시간을 남편이 맡으면 두 공통 점수의 합은 0
swap <- c(WAR("M", replace(std$M, "house", 2)), WAR("F", replace(std$F, "house", 1.5)))
cat("넘겨받은 가사 1시간: 남편", round(swap[1], 3), " 아내", round(swap[2], 3), "\n"); stopifnot(abs(sum(swap)) < 1e-9)

# 7-4. 출산 뒤 아내의 소득이 연 600만원 줄 때 여자가 보는 값(내 소득의 변화)과 남자가 보는 값(배우자의 소득)이 같음
fall <- c(mine = (B("M", std$M, keep = -600) - B("M", std$M)) / U, spouse = WAR("F", replace(std$F, "drop", 600)))
print(round(fall, 3)); stopifnot(abs(diff(fall)) < 1e-9, B("M", std$M, keep = -600, N = 0) == B("M", std$M, N = 0))

# 7-5. 배우자가 육아를 모두 맡으면 내가 맡는 돌봄은 공동생활이 끝난 뒤의 몫만 남음 (부부의 생존율을 1로 두면 0)
left <- c(care = sum((1 + d0)^-n * carey), spouse = sum((1 + d0)^-n * surv("M") * surv("F") * carey)) / U
print(round(left, 3)); stopifnot(abs(left[["care"]] - kid_tab[d == d0, care]) < 1e-9)


## 8. 그림: 내 한 시간의 값에 따른 맞춤 점수 ------------------------------------------
sides <- c(M = "남편 WAR (여자의 입장)", F = "아내 WAR (남자의 입장)")
line[, `:=`(side = factor(ifelse(who %in% c("A", "B"), sides[["M"]], sides[["F"]]), sides), type = ifelse(who %in% c("A", "C"), "소득이 높은 후보", "집안일을 많이 맡는 후보"))]
end <- line[p == max(p)]
cross <- flip[dd == d0, .(side = factor(sides[s], sides), p, war = mapply(function(ss, pp) OWN(if (ss == "M") "A" else "C", pp), s, p), lab = paste0(format(round(p, -3), big.mark = ","), "원"))]
plot_list <- list(
  own_by_hour = ggplot(line, aes(p / 1e4, war, color = type)) +
    geom_hline(yintercept = 0, linewidth = .4, color = "grey30") +
    geom_line(aes(group = who), linewidth = .9) +
    geom_segment(data = cross, aes(x = p / 1e4, xend = p / 1e4, y = war, yend = -Inf), color = "#333333", linewidth = .4, linetype = "22", inherit.aes = FALSE) +
    geom_point(data = cross, aes(p / 1e4, war), color = "#333333", size = 2.2, inherit.aes = FALSE) +
    geom_text(data = cross, aes(p / 1e4, min(line$war), label = lab), color = "#333333", size = 3.8, hjust = -.1, family = "NanumGothic", inherit.aes = FALSE) +
    geom_text(data = end, aes(label = who), color = "#333333", size = 4.2, hjust = -.7, family = "NanumGothic") +
    facet_wrap(~ side) +
    scale_color_manual(NULL, values = c("소득이 높은 후보" = "#257DE0", "집안일을 많이 맡는 후보" = "#F47230")) +
    scale_x_continuous("내 한 시간의 값 (만원)", breaks = 1:5, expand = expansion(c(.02, .1))) +
    scale_y_continuous("WAR (1 = 1억원)", labels = function(x) sub("-", "\u2212", x), breaks = seq(-4, 8, 2)) +
    theme_classic(base_size = 13, base_family = "NanumGothic") +
    theme(legend.position = "top", aspect.ratio = .85, strip.background = element_blank(), strip.text = element_text(face = "bold", size = 12), panel.grid.major.y = element_line(color = "grey92"),
          axis.line.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing = unit(1.2, "lines"))
)
ppt <- read_pptx()
for (nm in names(plot_list)) {
  ppt <- add_slide(ppt, layout = "Blank", master = "Office Theme") %>% ph_with(dml(ggobj = plot_list[[nm]]), location = ph_location_fullsize())
}
print(ppt, target = "Marriage_WAR_figure_v05.pptx")
