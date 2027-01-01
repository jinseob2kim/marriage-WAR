library(data.table);library(magrittr);library(jstable)
setwd("~/marriage-WAR")

# 국가데이터처 보도자료 통계표를 옮긴 값 (1인당, 천원/년, 85세는 85세 이상 평균)
# - 2024년 국민이전계정 (2026.9.17)      https://mods.go.kr/board.es?act=view&bid=11898&list_no=447028&mid=a10301130600
# - 2024년 국민시간이전계정 (2026.6.23)  https://mods.go.kr/board.es?act=view&bid=0084&list_no=445573&mid=a10301130900
# - 2025년 생명표 (2026.12.9)            https://mods.go.kr/board.es?act=view&bid=208&list_no=448236&mid=a10301060900
# 열 이름: yl 노동소득, rag 공공연령재배분, cg 공공소비, cp_edu/cp_oth 민간소비(교육/교육 외, 의료비 포함),
#          hp_/hc_ 무급 가사노동 생산/소비 (mng 가정관리, minor/adult 아이/성인 돌봄, vol 자원봉사)
a <- fread("data/nta_ntta_2024.csv")
lt <- fread("data/lifetable_2025.csv")

a <- a[c(1:86, rep(86, 15))] %>% .[, age := 0:100] %>% merge(lt, by = "age")   # 85세 이상 평균을 100세까지 적용


## 가족 장부의 한 줄: 한 사람이 1년에 만드는 것과 그 사람에게 들어가는 것 (만원/년)
# 세후 소득 = 노동소득 + 공공연령재배분 - 공공소비. 민간소비 - 민간연령재배분과 같은 값이라 가계가 실제로 쓸 수 있는 비자산소득임
# (공공자산재배분을 빼고 공공이전만 쓰면 이 예산식이 맞지 않음. analysis.R 5-3 에서 확인)
a[, y := (yl + rag - cg) / 10]
a[, h_house := hp_mng / 10]                           # 가사 생산 (직종별 대체임금으로 평가)
a[, h_care := (hp_minor + hp_adult) / 10]             # 돌봄 생산
a[, e_edu := cp_edu / 10]                             # 가족이 낸 교육비
a[, e_minor := hc_minor / 10]                         # 아이로서 받은 돌봄
a[, e_adult := hc_adult / 10]                         # 성인으로서 받은 돌봄
a[, c_live := (cp_oth + hc_mng) / 10]                 # 생활비 = 교육 외 민간소비 + 소비한 가사서비스
a[, net_prod := y + h_house + h_care - e_edu - e_minor - e_adult]   # kappa = 0: 생산 기준
a[, net_left := net_prod - c_live]                       # kappa = 1: 잔액 기준 (v0.3의 순자산)

# 0.5판: 생활비를 돈과 시간으로 구분. 한 사람 때문에 드는 돈(c_money)과 생기는 가사(e_house)
a[, c_money := cp_oth / 10]
a[, e_house := hc_mng / 10]
# 자녀 1명: 평생 만드는 값과 30세 전까지 들어가는 돈(생활비, 교육비), 시간(돌봄, 가사)
# 30세 = 가사와 돌봄까지 넣은 이 장부에서 평균인이 흑자로 바뀌는 나이 (net_left 가 양수로 바뀌는 나이)
a[, kid_make := y + h_house + h_care]
a[, kid_money := fifelse(age < 30, e_edu + c_money, 0)]
a[, kid_care := fifelse(age < 30, e_minor + e_adult, 0)]
a[, kid_time := kid_care + fifelse(age < 30, e_house, 0)]


varlist <- list(
  Base = "age",
  Flow = c("y", "h_house", "h_care", "e_edu", "e_minor", "e_adult", "c_live", "net_prod", "net_left"),
  Kid = c("c_money", "e_house", "kid_make", "kid_money", "kid_care", "kid_time"),
  Surv = c("lx_T", "Lx_T", "ex_T", "lx_M", "lx_F", "ex_M", "ex_F")
)

out <- a[, .SD, .SDcols = unlist(varlist)]

conti_vars <- names(out)
out[, (conti_vars) := lapply(.SD, as.numeric), .SDcols = conti_vars]

out.label <- jstable::mk.lev(out)
label_new <- c(age = "나이", y = "세후 소득", h_house = "가사", h_care = "돌봄", e_edu = "교육비", e_minor = "아이로서 받은 돌봄", e_adult = "성인으로서 받은 돌봄", c_live = "생활비",
               net_prod = "생산 기준 순기여", net_left = "잔액 기준 순기여", c_money = "생활비(돈)", e_house = "한 사람 때문에 생기는 가사",
               kid_make = "자녀가 만드는 값", kid_money = "자녀에게 쓰는 돈", kid_care = "자녀에게 필요한 돌봄", kid_time = "자녀에게 쓰는 시간(돌봄과 가사)",
               lx_T = "생존자 수", Lx_T = "정지인구", ex_T = "기대여명", lx_M = "생존자 수(남)", lx_F = "생존자 수(여)", ex_M = "기대여명(남)", ex_F = "기대여명(여)")
for (v in names(label_new)) out.label[variable == v, var_label := label_new[v]]
