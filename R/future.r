# basic dynamics ----

#'
#' future_vpaにインプットとして入れる将来予測の空のarrayを生成する関数
#'
#' @param res_vpa vpaの結果 (vpa関数の返り値)
#' @param nsim シミュレーションの繰り返し回数
#' @param nyear 将来予測の実施年数
#' @param plus_age プラスグループとして計算する行（年齢ではないことに注意）。デフォルト値（NULL）ならfuture_initial_year_name年にNA以外の数値が入っている一番大きい行をプラスグループの行とする。plus_ageという名前だが、plus_group=FALSEの場合には、たんに最大年齢になる。年齢の行数よりもプラスグループが小さいような場合（対馬マイワシなど）に対応。
#' @param plus_group プラスグループを考慮するかどうか。与えない場合、res_vpa$input$plus.groupの設定を引き継ぐ。ただし、inputを使ってdo.callする場合などにはうまく調整できないことがあるので、明示的に与えたほうがよいかも。
#' @param future_initial_year_name 将来予測の「初期値となる」年齢別資源尾数を参照する年。この年の年齢別資源尾数を使って翌年の個体群動態が将来予測で決定される
#' @param start_F_year_name 将来予測でF全体にmultiplierを乗じる場合、multiplierを乗じる最初の年
#' @param start_biopar_year_name 生物パラメータを将来の生物パラメータとして設定された値に置き換える年の最初の年
#' @param start_random_rec_year_name 将来の加入を再生産関係から予測する最初の年
#' @param waa_year 将来の年齢別体重を過去の平均値とする場合、過去のパラメータを平均する期間, maa_year, M_yearも同様
#' @param waa 将来の年齢別体重を直接与える場合, maa, M_yearも同様
#' @param waa_fun FALSE: 使わない、TRUE: log(weight)~log(number)の回帰式から将来のweightを予測する,
#' @param waa_fun_name カスタマイズされたwaa_funを使う場合、その関数のオブジェクトの名前
#' @param waa_catch_fun FALSE: 使わない、TRUE: log(weight)~log(number)の回帰式から将来のweightを予測する
#' @param waa_catch_fun_name カスタマイズされたwaa_funを使う場合、その関数のオブジェクトの名前
#' @param maa_fun maturity ~ number の回帰式から将来のmaturityを予測する(暫定的、太平洋マダラでのみ利用)
#' @param maa_fun_name カスタマイズされたmaa_funを使う場合、その関数のオブジェクトの名前
#' @param start_waafun_year_name 上記の設定がスタートする最初の年。それ以外の年は上で設定されたパラメータが使われる
#' @param faa_year 将来のF(before ABC_year)を過去の平均値とする場合、平均をとる年を指定する。下のcurrentF, futureFが指定されている場合にはこの設定は無視される。
#' @param faa_year_future 将来のF(before ABC_year)を過去の平均値とする場合、平均をとる年を指定する。下のcurrentF, futureFが指定されている場合にはこの設定は無視される。NULLの場合faa_yearが用いられる
#' @param currentF start_ABC_yar_name以前に使うFのベクトル（いわゆるcurrent F）
#' @param futureF  start_ABC_yar_name以降に使うFのベクトル（いわゆるFmsy）
#' @param currentF_rand TRUEの場合、faa_yearで指定された範囲のFから年齢別にランダムサンプリングする（currentFはNULLとする）
#' @param futureF_rand TRUEの場合、faa_year_futureで指定された範囲のFから年齢別にランダムサンプリングする（currentFはNULLとする）
#' @param start_ABC_year_name HCRを有効にする年
#' @param HCR_beta HCRのbeta
#' @param HCR_Blimit HCRのBlimit
#' @param HCR_Bban HCRのBban
#' @param HCR_year_lag HCRするときにいつのタイミングのssbを参照するか.0の場合、ABC計算年のSSBを参照する。正の値1を入れると1年前のssbを参照する
#' @param HCR_beta_year betaを年によって変える場合。tibble(year=2020:2024, beta=c(1.3,1.2,1.1,1,0.9))　のようにtibble形式で与える。HCR_betaで設定されたbetaは上書きされる。
#' @param HCR_Blimit_year Blimitを年によって変える場合。tibble(year=2020:2024, Blimit=c(1.3,1.2,1.1,1,0.9))　のようにtibble形式で与える。HCR_Blimitで設定されたBlimitは上書きされる。
#' @param HCR_Bban_year Bbanを年によって変える場合。tibble(year=2020:2024, Bban=c(1.3,1.2,1.1,1,0.9))　のようにtibble形式で与える。HCR_Bbanで設定されたBbanは上書きされる。
#' @param HCR_TAC_reserve_rate TACの取り残し率。マイナス値を入れれば前借りもできる。年・シミュレーションごとに長さを揃えたベクトルで与えてよく、sim間・年間で取り残し(正)と前借り(負)が混在していてもよい（simごとに方向別に繰越が計算される。HCR_carry_compound・HCR_TAC_adjustとの併用も可）。
#' @param HCR_reserve_denom 取り残し率(HCR_TAC_reserve_rate)を「どの量に対する割合」とみなすか。"original_ABC_plus"（既定・スケトウ等）＝当年ABCに前年からの繰越/前借りを精算した「実際に使える量」(original_ABC_plus)に対する割合（取り残し量＝その量×率なので、繰越が増えれば取り残し量も増える）。"original_ABC"（カタクチ等）＝当年の素のABC（繰越と無関係, original_ABC）に対する割合（取り残し量＝ABC×率で固定）。
#' @param HCR_carry_compound 繰り越し（取り残し=HCR_TAC_reserve_rate>0）のとき、繰り越した分を翌年以降に積み上げるか。FALSE（既定）＝もとのABCを基準にするので繰り越せるのはもとのABC以下・1年限り（取り残した分が翌年以降にさらに積み上がらない）。TRUE＝繰越込みの量を基準にするので繰越分も翌年へ繰り越され、もとのABCを超えて積み上がりうる。前借り（borrowing）時は使われない。
#' @param HCR_TAC_preABC 管理開始年(start_ABC_year_name)の前年の実際のTAC。与えると、前年の漁獲量（fix_wcatchで固定した値、または将来予測で計算された値）との差 TAC - 漁獲量 を管理開始年に持ち込む（simごとに計算）。正（取り残し）なら繰り越しとして管理開始年のABCに足し、負（TAC超過）なら繰り入れとして差し引く（差し引いた結果が負になる場合は、その年の漁獲を0とし残りは翌年に繰り越さない）。list(TAC=40000, max_rate=0.1) のようにリストで与える。TACは単一の値か、nsimの長さのベクトル。max_rateは持ち込み量の上限（TACに対する割合）で、繰り越し・繰り入れとも絶対値で TAC × max_rate までにする（単一の値かnsimの長さのベクトル。省略またはNAなら上限なし）。使わない場合はNA（既定）。管理開始年のHCR_TAC_reserve_rateがNAの場合はエラーになる（持ち込み分を使い切るなら0にする）。
#' @param HCR_TAC_adjust B&B（前借り・繰越）設定での「前借り返却額」を、推定ABCと真のABCの差にもとづいて繰越枠の範囲内で調整する。-1 下方向にadjust, 0 上下方向にadjust, 1 上方向のみadjust, 用いない場合はNA。do_MSE=TRUEのみ。繰越枠の上限を無視してexpect_wcatchを直接上書きする\code{future_vpa()}の\code{MSE_TAC_revise}とは別物。 
#' @param HCR_TAC_upper_CV 漁獲量が前年の漁獲量のHCR_TAC_upper_CV倍と比較し、それよりも変化が大きい場合には前年の漁獲量xHCR_TAC_upper_CVを上限とする。単一の値か、tibble形式 tibble(year=2020:2024, TAC_upper_CV=rep(0.1,5)) で与える
#' @param HCR_TAC_lower_CV 漁獲量が前年の漁獲量のHCR_TAC_lower_CV倍と比較し、それよりも変化が大きい場合には前年の漁獲量xHCR_TAC_lower_CVを下限とする。単一の値か、tibble形式 tibble(year=2020:2024, TAC_lower_CV=rep(0.1,5)) で与える
#' @param Pope 漁獲方程式にPopeの近似式を使うかどうか。与えない場合には、VPAのオプションが引き継がれる
#' @param p.pope Popeの式でどこで漁獲するか（0.5=年の真ん中）。与えない場合には、VPAのオプションが引き継がれる
#' @param HCR_function_name デフォルトは"HCR_default" ここを変更(関数名を文字列で与える。関数は別に定義しておく)すると自作のHCRが適用される。その場合、データのほうで定義されているbeta, Blimit, Bbanなど、同じ名前のものは有効
#' @param fix_recruit 将来予測において再生産関係を無視して加入量を一定値で与える場合、その加入の値。list(year=2020, rec=1000)のように与える。
#' @param fix_wcatch 将来予測において漁獲量をあらかじめ決める場合
#' @param res_SR 再生産関係の推定関数 (fit.SR　of fit.SRregime) の返り値
#' @param seed_number 乱数のシードの数
#' @param resid_type 加入量の残差の発生方法。"lognormal":対数正規分布, "resample": リサンプリング, "backward": backward resampling
#' @param bias_correction 将来予測でバイアス補正をするかどうか
#' @param resample_year_range "resampling", "backward"で有効。年の範囲を入れると、対象とした年の範囲で計算される残差を用いる。
#' @param backward_duration "backward"の場合、何年で１ブロックとするか。"backward"で有効。デフォルトは5 。
#' @param recruit_intercept 将来の加入の切片。将来の加入は R=f(ssb) + intercept となる。
#' @param setting_release より詳細な放流シナリオを設定する場合. 将来の放流数は list(number=tibble(value=)) or list(number=tibble(year=))) or list(number=tibble(year=xxx, value=xxx))) として与える。yearのみ単独で与えるのは過去年を与え、その期間の平均放流数を使う。yearとvalueの両方を与える場合には、将来年が想定されており、その年の放流尾数をvalueとして用いる。例えば tibble(year=c(2021:2100), value=c(100,200,rep(300,length(21:2100)-2)) と与えると2021,2022年は100, 200匹の総放流尾数、2023年以降は300匹となる。年は、実際に将来予測を実施するよりも十分長い年数を与えること（長すぎても問題はないので）。将来の添加効率も list(rate=tibble(value=)) or list(rate=tibble(year=))) として与える。この場合のyearは過去年。valueを与えると、与えたvalueのベクトルからランダムサンプリングされる。結果的にsetting_release = list(number=tibble(year=1990:2000), rate=tibble(value=c(0.4, 0.5, 0.3))) みたいな、リストの中に２つのtibbleが入ったちょっとややこしい構造になります。この将来予測へのデータにはres_vpaとres_SR$input$SRdataの両方に放流に関するデータが格納されています。過去の放流データをどちらのソースからとってくるかについても、data_source="SR" or "VPA"で選択してください。setting_releaseで指定されない限り、デフォルトはVPA結果からとってきます。
#' @param model_average_option model averagingをする場合のオプション. SR_matのlistとweightをlist形式で入れる(list(SR_list=list(res_SR1,res_SR2),weight=c(0.5,0.5)))
#' @param regime_shift_option res_SRにfit.SRregimeの返り値を入れた場合に指定する。将来予測で再生産関係のどのフェーズがおこるかを指定する。list(future_regime=将来のregimeの仮定。keyで指定された番号を入れる)
#' @param special_setting list形式で与えるmake_future_dataの返り値のdataと同じ名前の要素について、最後にデータをここで示されたarrayのシミュレーション1回めの値で上書きする。arrayのデータに対してのみ有効。
#' @param specific_waa_future 将来年の特定年だけwaaを変える。tibble("2025"=c(10,20,30,40),"2026"=c(20,30,40,40))という形式で与える。
#' @param specific_waa.catch_future 将来年の特定年だけwaa.catchを変える
#' @param specific_maa_future 将来年の特定年だけmaaを変える
#' @param specific_M_future 将来年の特定年だけMを変える
#'
#' @return 以下の要素からなるリスト
#' \describe{
#' \item{\code{input}}{使用した引数のリスト。\code{do.call(make_future_data, input)}で計算を再現できる}
#' \item{\code{data}}{future_vpa関数に渡すデータのセット}
#' \item{\code{data$naa_mat, data$caa_mat, data$waa_mat, data$waa_catch_mat, data$maa_mat, data$M_mat, data$faa_mat}}{年齢×年数（VPA期間年＋将来予測年）×シミュレーション回数の3次元データ。順に、年齢別年別シミュレーション別の資源尾数、漁獲尾数、体重、漁獲量計算用の体重、成熟率、自然死亡係数、漁獲死亡係数。このうち、資源尾数はVPA期間年までのみデータが入っていて、\code{future_vpa}を実行することによってここに推定値が入る。\code{faa_mat}についても、future_vpa実行時にHCRなどの適用の設定によって適宜書き換えられる。}
#' \item{\code{data$SR_mat}}{
#'
#' }
#' }
#'
#' @export
#' @encoding UTF-8

make_future_data <- function(res_vpa,
                             nsim = 1000, # number of simulation
                             nyear = 50, # number of future year
                             plus_age  = NULL, # if null, equal to row number as plus group
                             plus_group = NULL,
                             future_initial_year_name = 2017,
                             start_F_year_name = 2018,
                             start_biopar_year_name=2018,
                             start_random_rec_year_name = 2018,
                             # biopar setting
                             waa_year, waa=NULL,
                             waa_catch_year, waa_catch=NULL,
                             waa_fun = FALSE,
                             start_waafun_year_name = start_biopar_year_name,
                             waa_fun_name = NA,
                             waa_catch_fun = FALSE,
                             start_waacatchfun_year_name = start_biopar_year_name,
                             waa_catch_fun_name = NA,
                             maa_year, maa=NULL,
                             maa_fun = FALSE,
                             maa_fun_name = NA,
                             start_maafun_year_name = start_biopar_year_name,
                             M_year, M=NULL,
                             more_process_error=NA, # c(0.3, 0.3, 0.5, ...) for age 1,2,3,...
                             # faa setting
                             faa_year=NULL,
                             faa_year_future=NULL,
                             currentF=NULL,
                             futureF=NULL,
                             currentF_rand=FALSE,
                             futureF_rand=FALSE,
                             currentF_rand_seed=1,
                             futureF_rand_seed=2,                             
                             # HCR setting (not work when using TMB)
                             start_ABC_year_name=2019,
                             HCR_beta=1,
                             HCR_Blimit=-1,
                             HCR_Bban=-1,
                             HCR_year_lag=0,
                             HCR_beta_year=NULL,
                             HCR_Blimit_year=NULL,
                             HCR_Bban_year=NULL,
                             HCR_TAC_reserve_rate=NA,
                             HCR_TAC_upper_CV=NA,
                             HCR_TAC_lower_CV=NA,
                             HCR_TAC_adjust=NA,
                             HCR_function_name="HCR_default",
                             HCR_reserve_denom="original_ABC_plus",
                             HCR_carry_compound=FALSE,
                             HCR_TAC_preABC=NA, # list(TAC=10000, max_rate=0.1) or list(TAC=10000)
                             # Other
                             Pope=res_vpa$input$Pope,
                             p.pope=res_vpa$input$p.pope,
                             fix_recruit=NULL, # list(year=2020, rec=1000)
                             fix_wcatch=NULL, # list(year=2020, wcatch=2000)
                             max_F=exp(10),
                             max_exploitation_rate=0.99,
                             # SR setting
                             res_SR=NULL,
                             seed_number=1,
                             scale_ssb=1,
                             scale_R=1,
                             resid_type="lognormal", # or resample or backward
                             bias_correction=TRUE,
                             resample_year_range=NA, # only when "resample" or backward
                             backward_duration=5, # only when backward
                             recruit_intercept=0, # number of additional recruitment (immigration or enhancement)
                             setting_release=NULL, # より詳細な放流シナリオを設定する場合
                             model_average_option=NULL,
                             regime_shift_option =NULL,
                             silent=FALSE,
                             # special
                             special_setting=NULL,
                             # specific biological parameters for future
                             specific_waa_future=NA,
                             specific_waa.catch_future=NA,
                             specific_maa_future=NA,
                             specific_M_future=NA
)
{

  argname <- ls()
  input <- lapply(argname,function(x) eval(parse(text=x)))
  names(input) <- argname

#  if(!is.na(HCR_TAC_reserve_rate  )) assertthat::assert_that(min(HCR_TAC_reserve_rate  ) >= 0)

  assertthat::assert_that(is.logical(waa_fun),
                          is.logical(waa_catch_fun),
                          is.logical(maa_fun),
                          is.logical(bias_correction))

  assertthat::assert_that(is.numeric(HCR_TAC_adjust)|is.na(HCR_TAC_adjust))

  # define age and year
  nage <- nrow(res_vpa$naa)
  age_name    <- as.numeric(rownames(res_vpa$naa))
  recruit_age <- min(as.numeric(rownames(res_vpa$naa)))

  vpa_nyear           <- ncol(res_vpa$naa)
  future_initial_year <- which(colnames(res_vpa$naa)==future_initial_year_name)
  if(length(future_initial_year)  ==0) stop("future_initial_year_name is invalid.")
  total_nyear         <- future_initial_year + nyear
  allyear_name        <- min(as.numeric(colnames(res_vpa$naa)))+c(0:(total_nyear-1))
  allyear_label       <- c(rep("VPA",future_initial_year),rep("future",nyear))
  start_random_rec_year  <- which(allyear_name==start_random_rec_year_name)
  if(length(start_random_rec_year)==0) stop("start_random_rec_year_name is invalid.")

  tmpdata <- tibble(allyear_name, allyear_label) %>%
    group_by(allyear_label) %>%
    summarize(start=min(allyear_name),end=max(allyear_name)) %>%
    arrange(start)
  if(is.null(plus_age)) plus_age <- max(which(!is.na(res_vpa$naa[,future_initial_year])))
  if(is.null(plus_group)) plus_group <- res_vpa$input$plus.group

  if(silent==FALSE){
      print(tmpdata)
      cat("plus.group =",plus_group,"\n")
      cat("Pope =",Pope,"\n")
      cat("p.pope =",p.pope,"\n")
  }

  # define empty array
  waa_mat <- waa_catch_mat <- M_mat <- maa_mat <- naa_mat <- faa_mat <- caa_mat <- waa_catch_mat <-
    array(0, dim=c(nage, total_nyear, nsim),
          dimnames=list(age=age_name, year=allyear_name, nsim=1:nsim))
    class(waa_mat) <- class(M_mat) <- class(maa_mat) <- class(naa_mat) <- class(faa_mat) <- class(caa_mat) <- class(waa_catch_mat) <- "myarray"
  resid_name <- str_c("rand",2:(plus_age)) # for extra process error
  SR_mat <- array(0, dim=c(total_nyear, nsim, 15+length(resid_name)),
                  dimnames=list(year=allyear_name, nsim=1:nsim,
                                par=c("a","b","rho", #1-3
                                      "SR_type", # 4
                                      "rand_resid", # 5
                                      "deviance", #6
                                      "recruit","ssb",
                                      "intercept","sd",#9-10
                                      "bias_factor", #11
                                      "gamma", #12 gamma for shepherd
                                      "biomass","cbiomass", # add biomass statistics
                                      resid_name,
                                      #"rand1", "rand2", "rand3", "rand4", "rand5","rand6",
                                      "blank5")))

  #HCR_mat <- array(0, dim=c(total_nyear, nsim, 7),
  HCR_mat <- array(0, dim=c(total_nyear, nsim, 9),
                   dimnames=list(year=allyear_name, nsim=1:nsim,
                                 par=c("beta","Blimit","Bban","year_lag", #1-4
                                       "expect_wcatch",# 5 漁獲量。ここにあらかじめ値を入れているとこの漁獲量どおりに漁獲する
                                       # 以下、取り残し用の設定
                                       "TAC_reserve_rate", # 6 全漁獲可能量の何割まで獲り残すか      #
                                       "TAC_upper_CV", # 7 漁獲量の変動の上側の上限
                                       "TAC_lower_CV", # 8 漁獲量の変動の下側の下限
                                       "TAC_adjust" # 9 返却のさいにTACの調整をするかどうか
                                       )))
  class(SR_mat)  <- "myarray"
  class(HCR_mat) <- "myarray"

  HCR_mat[,,"Blimit"] <- HCR_mat[,,"Bban"] <- -1
#  HCR_mat[,,"beta"] <- HCR_mat[,,"beta_gamma"] <- 1
  HCR_mat[,,"beta"] <- 1
  HCR_mat[,,"TAC_reserve_rate"] <- NA
  HCR_mat[,,"TAC_upper_CV"] <- NA
  HCR_mat[,,"TAC_lower_CV"] <- NA
  HCR_mat[,,"TAC_adjust"] <- NA

  # fill vpa data
  waa_mat[,1:vpa_nyear,] <- as.matrix(res_vpa$input$dat$waa)
  maa_mat[,1:vpa_nyear,] <- as.matrix(res_vpa$input$dat$maa)
  M_mat  [,1:vpa_nyear,] <- as.matrix(res_vpa$input$dat$M)
  faa_mat[,1:vpa_nyear,] <- as.matrix(res_vpa$faa)
  naa_mat[,1:vpa_nyear,] <- as.matrix(res_vpa$naa)
  caa_mat[,1:vpa_nyear,] <- as.matrix(res_vpa$input$dat$caa)
  if(class(res_vpa)[1]=="sam") caa_mat[,1:vpa_nyear,] <- as.matrix(res_vpa$caa) #SAMの場合推定されたCAAを使う

  waa_mat <- make_array(waa_mat, waa, waa_year, start_biopar_year_name, specific_value=specific_waa_future)
  maa_mat <- make_array(maa_mat, maa, maa_year, start_biopar_year_name, specific_value=specific_maa_future)
  M_mat   <- make_array(M_mat  , M  , M_year  , start_biopar_year_name, specific_value=specific_M_future)

  if(is.null(res_vpa$input$dat$waa.catch)){
    waa_catch_mat <- waa_mat
  }
  else{
    waa_catch_mat[,1:vpa_nyear,] <- as.matrix(res_vpa$input$dat$waa.catch)
    waa_catch_mat <- make_array(waa_catch_mat, waa_catch, waa_catch_year, start_biopar_year_name, specific_value=specific_waa.catch_future)
  }

  # set SR parameter
  SR_mat <- set_SR_mat(res_vpa=res_vpa,
                       res_SR=res_SR,
                       SR_mat=SR_mat, seed_number=seed_number,
                       start_random_rec_year_name=start_random_rec_year_name, resid_type=resid_type,
                       resample_year_range=resample_year_range,
                       bias_correction=bias_correction,
                       recruit_intercept=recruit_intercept,
                       recruit_age=recruit_age,
                       setting_release=setting_release,
                       backward_duration=backward_duration,
                       scale_ssb=scale_ssb,
                       scale_R  =scale_R,
                       model_average_option=model_average_option,
                       regime_shift_option=regime_shift_option,
                       fix_recruit=fix_recruit,
                       more_process_error=more_process_error)

  naa_mat[1,,] <- SR_mat[,,"recruit"]

  # set F & HCR parameter
  start_F_year <- which(allyear_name==start_F_year_name)
  start_ABC_year <- which(allyear_name==start_ABC_year_name)
  if(is.null(faa_year_future)) faa_year_future <- faa_year
  faa_mat <- make_array(faa_mat, currentF, faa_year, start_F_year_name, rand=currentF_rand,rand_seed=currentF_rand_seed)

  # set faa after management and HCR setting
  if(length(start_ABC_year)>0){
    faa_mat <- make_array(faa_mat, futureF,  faa_year, start_ABC_year_name, rand=futureF_rand,rand_seed=futureF_rand_seed)
    nn <- start_ABC_year:total_nyear    
    HCR_mat[nn,,"beta"    ] <- HCR_beta
    HCR_mat[nn,,"Blimit"  ] <- HCR_Blimit
    HCR_mat[nn,,"Bban"    ] <- HCR_Bban
    HCR_mat[nn,,"year_lag"] <- HCR_year_lag
    HCR_mat[nn,,"TAC_reserve_rate"]   <- rep(HCR_TAC_reserve_rate, length.out=length(nn))
    HCR_mat[nn,,"TAC_adjust"]   <- rep(HCR_TAC_adjust , length.out=length(nn))

    assign_HCR_ <- function(HCR_mat, HCR_year, target){
      if(!is.null(HCR_year)){
        assert_that(all(c("year",target)%in%names(HCR_year)))
        tmp <- which(dimnames(HCR_mat)[[1]] %in% as.character(HCR_year$year) )
        tmp2 <- which(as.character(HCR_year$year)%in% dimnames(HCR_mat)[[1]] )
        if(length(tmp)>0){
          tmp3 <- HCR_year[target][1] %>% unlist() %>% as.numeric()
          HCR_mat[tmp,,target] <- tmp3[tmp2]
        }
      }
      return(HCR_mat)
    }

    HCR_mat <- assign_HCR_(HCR_mat, HCR_beta_year,   target="beta")
    HCR_mat <- assign_HCR_(HCR_mat, HCR_Blimit_year, target="Blimit")
    HCR_mat <- assign_HCR_(HCR_mat, HCR_Bban_year,   target="Bban")

    # set upper and lower limit of TAC
    if(!is.list(HCR_TAC_upper_CV)){
      HCR_mat[start_ABC_year:total_nyear,,"TAC_upper_CV"] <- HCR_TAC_upper_CV
    }else{
      HCR_mat <- assign_HCR_(HCR_mat, HCR_TAC_upper_CV,   target="TAC_upper_CV")
    }
    if(!is.list(HCR_TAC_lower_CV)){
      HCR_mat[start_ABC_year:total_nyear,,"TAC_lower_CV"] <- HCR_TAC_lower_CV
    }else{
      HCR_mat <- assign_HCR_(HCR_mat, HCR_TAC_lower_CV,   target="TAC_lower_CV")
    }
  }
  else{
    start_ABC_year <- max(allyear_name) + 10
  }

  # when fix wcatch
  # VPA期間中のwcatchをfixするかどうか？？
  #    if(isTRUE(Pope)){
  #        tmp <- naa_mat*(1-exp(-faa_mat))*exp(-M_mat/2) * waa_catch_mat
  #    }
  #    else{
  #        tmp <- naa_mat*(1-exp(-faa_mat-M))*faa_mat/(faa_mat+M) * waa_catch_mat
  #    }
  #    HCR_mat[,,"wcatch"] <- apply(tmp,c(2,3),sum)
  HCR_mat[as.character(fix_wcatch$year), ,"expect_wcatch"] <- fix_wcatch$wcatch

  # TMB用にNAのカラムを0に置き換える
  waa_mat[is.na(waa_mat)] <- 0
  waa_catch_mat[is.na(waa_catch_mat)] <- 0
  maa_mat[is.na(maa_mat)] <- 0
  M_mat  [is.na(M_mat)  ] <- 0
  faa_mat[is.na(faa_mat)] <- 0
  naa_mat[is.na(naa_mat)] <- 0
  caa_mat[is.na(caa_mat)] <- 0


  # set data and parameter for TMB
  tmb_data <- list(naa_mat=naa_mat,
                   caa_mat=caa_mat,
                   SR_mat=SR_mat,
                   waa_mat = waa_mat,
                   waa_catch_mat = waa_catch_mat,
                   maa_mat = maa_mat,
                   M_mat = M_mat,
                   faa_mat = faa_mat,
                   Pope = as.numeric(Pope),
                   p_pope = p.pope,
                   total_nyear = total_nyear,
                   future_initial_year = future_initial_year,
                   start_ABC_year=start_ABC_year,
                   start_random_rec_year=start_random_rec_year,
                   nsim = nsim,
                   nage = nage,
                   plus_age = plus_age,
                   plus_group = plus_group,
                   recruit_age = recruit_age,
                   max_exploitation_rate=max_exploitation_rate,
                   max_F=max_F,
                   scale_ssb=scale_ssb,
                   scale_R  =scale_R,
                   HCR_mat = HCR_mat,
                   obj_stat = 0, # 0: mean, 1:geomean
                   objective = 0, # 0: MSY, 1: PGY, 2: percentB0 or Bempirical
                   obj_value = -1,
                   HCR_function_name=HCR_function_name,
                   HCR_reserve_denom=HCR_reserve_denom,
                   HCR_carry_compound=HCR_carry_compound,
                   HCR_TAC_preABC=HCR_TAC_preABC
  )

  if(isTRUE(waa_fun)){
    waa_rand_mat <- array(0,dim=c(nage,total_nyear,nsim),
                          dimnames=list(age=age_name, year=allyear_name, nsim=1:nsim))
    waa_par_mat <- array(0,dim=c(nage,nsim,3),
                         dimnames=list(age=age_name, nsim=1:nsim, pars=c("sd", "b0", "b1")))
    class(waa_rand_mat) <- class(waa_par_mat) <- "myarray"
    waa_fun_year <- which(allyear_name %in% start_waafun_year_name:max(allyear_name))
    if(is.na(waa_fun_name)){
      for(a in 1:nage){
        for(i in 1:nsim){
          log.w <- as.numeric(log(waa_mat[a,,i]))
          log.n <- as.numeric(log(naa_mat[a,,i]))
          observed <- log.n>-Inf
          log.w <- log.w[observed]
          log.n <- log.n[observed]
          tmp <- lm(log.w~log.n)
          waa_par_mat[a,i,c("b0","b1")] <- as.numeric(tmp$coef[1:2])
          waa_par_mat[a,i,c("sd")] <- sqrt(mean(tmp$residual^2))
          waa_rand_mat[a,observed,i] <- tmp$residual
          waa_rand_mat[a,waa_fun_year,i] <- rnorm(length(waa_fun_year),-0.5*waa_par_mat[a,i,c("sd")]^2,waa_par_mat[a,i,c("sd")])
        }}
    }
    else{
      dimnames(waa_par_mat)[[3]] <- c("waa_fun_name", "x1","x2")
      waa_par_mat[,,1] <- waa_fun_name
      waa_rand_mat[,waa_fun_year,] <- 1
    }
    tmb_data$waa_rand_mat <- waa_rand_mat
    tmb_data$waa_par_mat <- waa_par_mat
    tmb_data$waa_mat[,waa_fun_year,] <- 0
  }


  if(isTRUE(waa_catch_fun)){
    waa_catch_rand_mat <- array(0,dim=c(nage,total_nyear,nsim),
                                dimnames=list(age=age_name, year=allyear_name, nsim=1:nsim))
    waa_catch_par_mat <- array(0,dim=c(nage,nsim,3),
                               dimnames=list(age=age_name, nsim=1:nsim, pars=c("sd", "b0", "b1")))
    class(waa_catch_rand_mat) <- class(waa_catch_par_mat) <- "myarray"
    waa_catch_fun_year <- which(allyear_name %in% start_waacatchfun_year_name:max(allyear_name))
    if(is.na(waa_catch_fun_name)){
      for(a in 1:nage){
        for(i in 1:nsim){
          log.w <- as.numeric(log(waa_catch_mat[a,,i]))
          log.n <- as.numeric(log(naa_mat[a,,i]))
          observed <- log.n>-Inf
          log.w <- log.w[observed]
          log.n <- log.n[observed]
          tmp <- lm(log.w~log.n)
          waa_catch_par_mat[a,i,c("b0","b1")] <- as.numeric(tmp$coef[1:2])
          waa_catch_par_mat[a,i,c("sd")] <- sqrt(mean(tmp$residual^2))
          waa_catch_rand_mat[a,observed,i] <- tmp$residual

          # 特別なwaa_funを使っていないけどwaa_catch_funとcaa_funの両方を使っている場合
          # 両者の乱数をSDで調整してから一致させる
          if(waa_fun==TRUE && is.na(waa_fun_name)){
            waa_catch_rand_mat[a,waa_catch_fun_year,i]  <- waa_rand_mat[a,waa_catch_fun_year,i] *
              waa_catch_par_mat[a,i,c("sd")]/waa_par_mat[a,i,c("sd")]
            warning("暫定的にwaa_funとwaa_catch_funで同じ年・年齢の場合には同じ正規化された残差を使うことにします。このオプションには今後より妥当な設定についての検討が必要です（漁獲量計算用の体重と資源量計算用の体重が同じ場合には大丈夫です）\n")
          }
          else{
            waa_catch_rand_mat[a,waa_catch_fun_year,i] <- rnorm(length(waa_catch_fun_year),-0.5*waa_catch_par_mat[a,i,c("sd")]^2,waa_catch_par_mat[a,i,c("sd")])
          }
        }}
    }
    else{ # when using specific waa function
      dimnames(waa_catch_par_mat)[[3]] <- c("waa_catch_fun_name", "x1","x2")
      waa_catch_par_mat[,,1] <- waa_catch_fun_name
      waa_catch_rand_mat[,waa_catch_fun_year,] <- 1
    }
    tmb_data$waa_catch_rand_mat <- waa_catch_rand_mat
    tmb_data$waa_catch_par_mat <- waa_catch_par_mat
    tmb_data$waa_catch_mat[,waa_catch_fun_year,] <- 0
  }

  if(isTRUE(maa_fun)){
    maa_rand_mat <- array(0,dim=c(nage,total_nyear,nsim),
                          dimnames=list(age=age_name, year=allyear_name, nsim=1:nsim))
    maa_par_mat  <- array(0,dim=c(nage,nsim,5),
                          dimnames=list(age=age_name, nsim=1:nsim, pars=c("sd", "b0", "b1","min","max")))
    class(maa_rand_mat) <- class(maa_par_mat) <- "myarray"
    maa_fun_year <- which(allyear_name %in% start_maafun_year_name:max(allyear_name))

    if(is.na(maa_fun_name)){      
      for(a in 1:nage){
        for(i in 1:nsim){
          data_tmp <- data.frame(naa=naa_mat[a,,i], maa=maa_mat[a,,i])
          observed <- naa_mat[a,,i]>0
          tmp <- lm(maa~naa, data=data_tmp[observed,])
          maa_par_mat[a,i,c("b0","b1")] <- as.numeric(tmp$coef[1:2])
          maa_par_mat[a,i,c("sd")] <- sqrt(mean(tmp$residual^2))
          maa_par_mat[a,i,c("min")] <- min(maa_mat[a,,i])
          maa_par_mat[a,i,c("max")] <- max(maa_mat[a,,i])
          maa_rand_mat[a,observed,i] <- tmp$residual
          maa_rand_mat[a,maa_fun_year,i] <- rnorm(length(maa_fun_year),-0.5*maa_par_mat[a,i,c("sd")]^2,maa_par_mat[a,i,c("sd")])
        }}
    }else{# maa_fun_nameを使う場合
      dimnames(maa_par_mat)[[3]][1] <- c("maa_fun_name")
      maa_par_mat[,,1] <- maa_fun_name
      maa_rand_mat[,maa_fun_year,] <- 1      
    }
    tmb_data$maa_rand_mat <- maa_rand_mat
    tmb_data$maa_par_mat <- maa_par_mat    
    tmb_data$maa_mat[,maa_fun_year,] <- 0
  }

  if(!is.null(special_setting)){
    set_name <- names(special_setting)
    for(i in seq_len(length(set_name))){
      if(!set_name[[i]] %in% names(tmb_data))
        stop(paste0("special_setting: '", set_name[[i]], "' は tmb_data に存在しません"))
      tmb_data[[ set_name[[i]] ]][] <- special_setting[[i]][]
    }
  }

  return(tibble::lst(data=tmb_data,input=input))
}

#' 将来予測の実施関数
#'
#' @param tmb_data make_future_dataの返り値。将来の生物パラメータや再生産関係のシナリオを年齢×年×シミュレーション回数で指定した様々なarrayが含まれる。
#' @param optim_method "none"の場合、通常の将来予測を実施. "R": 以下のobj関係の設定とあわせてMSYなどを探索する. "tmb"もあるが、限定した設定でしか使えない
#' @param SPR_target 目標とする\%SPR。NULL以外の値の場合、過去〜将来のそれぞれの年・シミュレーションが、目標とするF\%SPRに対して何倍にあたるか(F/Ftarget)を計算して、HCR_realizedの"Fratio"に入れる。HCRが生きている年については"beta_gamma"と一致するはず。
#' @param max_F 漁獲量一定方策を実施する際のF at ageの最大値の上限（将来的にはmake_future_data関数に入れたい)
#' @param max_exploitation_rate 漁獲量一定方策を実施する際のMを考慮した上での漁獲率の上限（将来的にはmake_future_data関数に入れたい)
#' @param do_MSE 簡易MSEを実施するか
#' @param MSE_input_data 簡易MSEを実施する場合、ABC計算するための将来予測を実施するための設定ファイル
#' @param MSE_nsim 簡易MSEを実施する場合、ABC計算するための将来予測の繰り返し回数。
#' @param MSE_sd 簡易MSEをする場合の加入変動の大きさ。ここをゼロにすれば決定論的な将来予測の値を得られる。その場合MSE_nsimは自動的に２に設定される。単純なモデルの場合、ここがゼロでも多分問題ない。モデル平均を使っている場合にはちゃんとした簡易MSEをすること。リサンプリングオプションの場合も使えない。
#' @param MSE_TAC_revise 簡易MSE（do_MSE=TRUE）専用の、簡易的・試験的なTAC補正オプション。各シミュレーションで推定ABC（assessmentにもとづくexpect_wcatch）と真のABC（真のFで漁獲した場合の漁獲量real_true_catch）を比較し、片方向のずれだけをTACに反映する。NA=補正しない（既定）。1=推定ABCが真のABCより大きい（上振れ）simのみTACを真のABCまで引き下げる。-1=推定ABCが真のABCより小さい（下振れ）simのみTACを真のABCまで引き上げる。
#' make_future_dataで設定する\code{HCR_TAC_adjust}と目的は似るが次の点で異なる: (1)繰越・前借り（B&B）の機構を経由せず、繰越計算の後にexpect_wcatchを直接上書きする、(2)繰入・繰越率による上限がかからない、(3)\code{future_vpa()}の引数として与える（\code{HCR_TAC_adjust}は\code{make_future_data()}でHCR_matに設定し、前借りの返却額を繰越枠の範囲内で調整する正規の経路）。なお本オプションは、TACの上方修正のみ・下方修正のみが行われた場合に結果がどうなるかを見る目的で試験的に追加されたもので、繰越枠を尊重する通常運用では\code{HCR_TAC_adjust}を用いる。
#' @param objective MSY:MSYの推定、PGY:PGYの値をobj_valueに入れる、percentB0:B0パーセント、何％にするかはobj_valueで指定, SSB:obj_valueで指定した特定の親魚資源量に一致するようにする
#' @param obj_stat 目的関数を計算するときに利用する計算方法（"mean"だと平均、"median"だと中央値、"geomean"だと幾何平均）
#' @param obj_value 目的とする値
#'
#' @export
#' @encoding UTF-8

future_vpa <- function(tmb_data,
                       optim_method="none", # or "R" or "none" or "tmb"
                       multi_init = 1,
                       multi_lower = 0.0001,
                       multi_upper = 10,
                       objective ="MSY", # or PGY, percentB0, Bempirical
                       obj_value = 0,
                       obj_stat  ="mean",
                       do_MSE=FALSE,
                       MSE_input_data=NULL,
                       MSE_nsim=NULL,
                       MSE_sd=NULL,
                       MSE_catch_exact_TAC=FALSE, # or -1, 1
                       MSE_TAC_revise=NA,
                       compile=FALSE,
                       output_format="new",
                       attach_input=TRUE,
                       SPRtarget=NULL,
                       calc_SPR_year_name=NULL){

  argname <- ls()
  input <- lapply(argname,function(x) eval(parse(text=x)))
  names(input) <- argname

  # conversion of estimation option
  tmb_data$objective <-
    dplyr::case_when(objective=="MSY"   ~ 0,
                     objective=="PGY"   ~ 1,
                     objective=="SSB"   ~ 2)
  tmb_data$obj_stat <-
    dplyr::case_when(obj_stat=="mean"    ~ 0,
                     obj_stat=="geomean" ~ 1,
                     obj_stat=="median"  ~ 2)
  tmb_data$obj_value <- obj_value

  if(optim_method=="tmb"){
    if(!is.null(tmb_data$waa_par_mat) || !is.null(tmb_data$maa_par_mat) || !is.null(tmb_data$waa_catch_par_mat)){
      cat("Warning: waa_fun and maa_fun option cannot be used in TMB. The optimization is conducted by R..\n")
      optim_method <- "R"
  }}

  if(optim_method=="tmb"){

    #        if(!is.null(rec_new) | !is.null(wcatch_fix)){
    #            stop("rec_new or wcatch_fix option cannot be used in \"tmb\" option\n")
    #        }
    tmb_data$HCR_function_name <- NULL

    # comple & load cpp file
    use_rvpa_tmb(TmbFile = "est_MSY_tmb",
                 CppDir = system.file("executable",package="frasyr"),
                 RunDir = getwd(), overwrite=compile)

    objAD <- TMB::MakeADFun(tmb_data, list(x=log(multi_init)), DLL="est_MSY_tmb")
    msy_optim <- nlminb(objAD$par, objAD$fn, gr=objAD$gr,
                        lower=list(x=log(multi_lower)),
                        upper=list(x=log(multi_upper)))#,contol=nlminb_control)

    multi <- as.numeric(exp(msy_optim$par))
    msy <- exp(-msy_optim$objective)
    ad_report <- objAD$report()

    res_future <- naming_adreport(tmb_data, ad_report)
    res_future$multi <- multi
  }

  #--- R
  if(optim_method=="R" | optim_method=="none"){

    tmb_data$do_MSE <- do_MSE
    tmb_data$MSE_input_data <- MSE_input_data
    tmb_data$MSE_nsim <- MSE_nsim
    tmb_data$MSE_sd <- MSE_sd
    tmb_data$MSE_catch_exact_TAC <- MSE_catch_exact_TAC
    tmb_data$MSE_TAC_revise <- MSE_TAC_revise

    R_obj_fun <- function(x, tmb_data, what_return="obj"){
      tmb_data$x <- x
      tmb_data$what_return <- what_return
      obj <- safe_call(future_vpa_R, tmb_data)
      return(obj)
    }

    if(optim_method=="R"){
      # nlminbを使うとrangeによって壁に当たることがある。optimizeを使ったほうがよさそうなので、optimizeに変更
      # 一方、tmbはnlminbでないとうまくいかないらしい
      #            msy_optim <- nlminb(start=0, objective=R_obj_fun, tmb_data=tmb_data,
      #                                lower=list(x=log(multi_lower)), upper=list(x=log(multi_upper)))
      #            tmb_data$x <- msy_optim$par
      msy_optim <- optimize(R_obj_fun,lower=log(multi_lower),
                            upper=log(multi_upper), tmb_data=tmb_data)
      tmb_data$x <- msy_optim$minimum

    }
    else{
      tmb_data$x <- log(multi_init)
    }
    tmb_data$what_return <- "stat"
    res_future <- safe_call(future_vpa_R, tmb_data)
  }

  res_future$input <- input

  if(output_format!="new"){
    res_future <- format_to_old_future(res_future)
  }
  else{
    class(res_future) <- "future_new"
  }
  if(!isTRUE(attach_input)) res_future$input <- NULL

  # modify results
  # remove HCR control parameter before start_ABC_year
  if(length(tmb_data$start_ABC_year)>0){
    maxyear <- min(tmb_data$start_ABC_year-1, dim(res_future$HCR_mat)[[1]])
    res_future$HCR_mat[1:maxyear,,] <- NA
  }
  
  # add Fratio if needed
  if(!is.null(SPRtarget)){
    if(is.null(calc_SPR_year_name)){
       calc_SPR_year <- 1:dim(res_future$faa)[[2]]
    }
    else{
       calc_SPR_year <- which(dimnames(res_future$faa)[[2]] %in% calc_SPR_year_name)
    }

    for(i in calc_SPR_year){
      for(j in 1:dim(res_future$faa)[[3]]){
        if(j>2 &&
           all(res_future$faa[,i,j]==res_future$faa[,i,j-1]) &&
           all(res_future$waa[,i,j]==res_future$waa[,i,j-1]) &&
           all(res_future$waa_catch_mat[,i,j:(j-1)]==res_future$waa_catch_mat[,i,j:(j)]) &&
           all(res_future$maa[,i,j]==res_future$maa[,i,j-1]) &&
           all(res_future$M  [,i,j]==res_future$M  [,i,j-1])){
          res_future$HCR_realized[i,j,"Fratio"] <- res_future$HCR_realized[i,j-1,"Fratio"]
        }
        else{
          # どの範囲まで実際に考慮する年齢か？ <- VPA期間に途中でプラスグループが変わる資源への対応
          if(j < tmb_data$future_initial_year){
            tmp <- res_future$waa[,i,j]>0 # VPA期間はwaaにデータが入っているところを考慮すべき年齢とする
          }
          else{
            tmp <- 1:tmb_data$plus_age # 将来予測期間はplus_ageで指定された行を考慮すべき年齢とする
          }
          res_future$HCR_realized[i,j,"Fratio"] <-
            calc_Fratio(faa=res_future$faa[tmp,i,j],
                        waa=res_future$waa[tmp,i,j],
                        maa=res_future$maa[tmp,i,j],
                        M  =res_future$input$tmb_data$M_mat[tmp,i,j],
                        waa.catch=res_future$waa_catch_mat[tmp,i,j],
                        SPRtarget=SPRtarget,
                        plus_group=tmb_data$plus_group)
        }
      }}}

  res_future$summary <- derive_future_summary(res_future)
  return(res_future)

  # 足りないもの
  # 推定結果の簡易的グラフ(MSY_est_plot)
}

#' @export

future_vpa_R <- function(naa_mat,
                         caa_mat,
                         SR_mat,
                         waa_mat,
                         waa_catch_mat,
                         M_mat,
                         maa_mat,
                         faa_mat,
                         Pope,
                         p_pope,
                         total_nyear,
                         future_initial_year,
                         start_ABC_year, # the year for estimating multiplier F & conduct HCR
                         start_random_rec_year,
                         nsim,
                         nage,
                         plus_age,
                         plus_group,
                         recruit_age,
                         obj_stat,
                         objective,
                         obj_value,
                         x,
                         scale_ssb=1,
                         scale_R=1,
                         what_return="obj",
                         HCR_mat,
                         HCR_function_name,
                         HCR_reserve_denom,
                         HCR_carry_compound=FALSE,
                         HCR_TAC_preABC=NA,
                         max_F=exp(10),
                         max_exploitation_rate=0.99,
                         do_MSE=FALSE,
                         MSE_input_data=NULL,
                         MSE_nsim = NULL,
                         MSE_sd = NULL,
                         MSE_catch_exact_TAC=FALSE,
                         MSE_TAC_revise=NA,
                         waa_par_mat  = NULL, # option for waa_fun
                         waa_rand_mat = NULL,
                         waa_catch_par_mat  = NULL, # option for waa_catch_fun
                         waa_catch_rand_mat = NULL,
                         maa_par_mat  = NULL, # option for maa_fun
                         maa_rand_mat = NULL
){

  options(deparse.max.lines=10)
  has_non_na <- function(x) any(!is.na(x))

  # setting for density dependent biological parameter
  is_waa_fun <- !is.null(waa_par_mat)
  if(is_waa_fun) when_waa_fun <- apply(waa_mat[,,1],2,sum)==0
  is_waa_catch_fun <- !is.null(waa_catch_par_mat)
  if(is_waa_catch_fun) when_waa_catch_fun <- apply(waa_catch_mat[,,1],2,sum)==0
  is_maa_fun <- !is.null(maa_par_mat)
  if(is_maa_fun) when_maa_fun <- apply(maa_mat[,,1],2,sum)==0

  # maa_funは加入年齢(最若齢)が成熟している資源には対応していないので、その組み合わせの場合は止める
  # update_maa_mat内で maa[naa==0] <- 0 としており、加入が入る前に呼ばれる加入年齢の成熟率は
  # ゼロに固定される。しかも一度値が入ると再計算されないため、将来のSSBに加入年齢が反映されない
  # (recruit_ageによらず起こる。VPA期間の成熟率をみて、最若齢が成熟しているかを判定する)
  if(is_maa_fun){
    if(any(maa_mat[1,!when_maa_fun,] > 0, na.rm=TRUE)){
      stop("加入年齢(最若齢)が成熟している資源ではmaa_funを使えません。",
           "将来予測での加入年齢の成熟率がゼロに固定され、SSBに反映されないためです。",
           "maa_fun=FALSEにして成熟率を直接指定してください")
    }
  }

  # setting for specific function for waa_fun and maa_fun
  # update_waa_matなど、waaを更新する関数をオリジナル関数に置き換える
  if(is_waa_fun && dimnames(waa_par_mat)[[3]][1]=="waa_fun_name"){
    update_waa_mat <- get(waa_par_mat[1,1,"waa_fun_name"])
  }
  if(is_waa_catch_fun && dimnames(waa_catch_par_mat)[[3]][1]=="waa_catch_fun_name"){
    update_waa_catch_mat <- get(waa_catch_par_mat[1,1,"waa_catch_fun_name"])
  }
  if(is_maa_fun && dimnames(maa_par_mat)[[3]][1]=="maa_fun_name"){
    update_maa_mat <- get(maa_par_mat[1,1,"maa_fun_name"])
  }

  
  HCR_function <- get(HCR_function_name)
  allyear_name <- as.numeric(dimnames(SR_mat)[[1]])

  argname <- ls()
  tmb_data <- lapply(argname,function(x) eval(parse(text=x)))
  names(tmb_data) <- argname

  do_MSE <- isTRUE(do_MSE) # do_MSE=NULL (for old default option)
  validate_TAC_carryover_settings(HCR_mat, do_MSE) # 繰越設定の静的検査を冒頭で1回だけ実施
  # 持ち込みは管理開始年の前年(start_ABC_year-1)に決め打ち。管理開始年が予測期間外
  # （currentFシナリオの start_ABC_year_name=3000 など、HCRを使わない計算）では何もしない
  use_TAC_preABC <- has_non_na(unlist(HCR_TAC_preABC)) && start_ABC_year <= total_nyear
  if(use_TAC_preABC) validate_TAC_preABC(HCR_TAC_preABC, HCR_mat, start_ABC_year, future_initial_year, total_nyear, nsim)

  HCR_realized_name <- c("wcatch", "beta_gamma", "Fratio","reserved_catch","original_ABC","original_ABC_plus")
  HCR_realized <- array(0,dim=c(dim(HCR_mat)[[1]],dim(HCR_mat)[[2]],length(HCR_realized_name)),
                        dimnames=list(dimnames(HCR_mat)[[1]],
                                      dimnames(HCR_mat)[[2]],
                                      HCR_realized_name))
  class(HCR_realized) <- "myarray"

  # browser()
  if(isTRUE(do_MSE)){
    MSE_seed <- MSE_input_data$input$seed_number + 1
    if(!is.null(MSE_sd) && MSE_sd==0){
      MSE_nsim <- 2
      if(MSE_input_data$input$resid_type=="resampling"|MSE_input_data$input$resid_type=="backward")
        warning("MSE_sd=0 option cannot be used in resampling option")
    }
    if(!is.null(MSE_nsim)) MSE_input_data$input$nsim <- MSE_nsim
    if( is.null(MSE_nsim)) MSE_nsim <- MSE_input_data$input$nsim
    SR_MSE <- SR_mat
    SR_MSE[,,"recruit"] <- SR_MSE[,,"ssb"] <- 0
    # dimnames(SR_MSE)$par[12] <- "real_true_catch"
    # dimnames(SR_MSE)$par[13] <- "pseudo_true_catch"
    # errrorが出るため修正してみる
    # browser()
    tmpname <- dimnames(SR_MSE)[[3]]
    tmpname[tmpname=="cbiomass"] <- "real_true_catch"
    tmpname[length(tmpname)] <- "pseudo_true_catch"
    dimnames(SR_MSE)[[3]] <- tmpname

    # max_F, max_exploitation_rateはそのままMSEに引き継ぐとしたけどやめる
    #
    # max_F_MSE <- max_F; max_exploitation_rate_MSE <- max_exploitation_rate
  }

  F_mat <- N_mat <-  naa_mat
  F_mat[] <- N_mat[] <-  0
  class(F_mat) <- class(N_mat) <- "myarray"

  N_mat <- naa_mat
  spawner_mat <- apply(N_mat * waa_mat * maa_mat, c(2,3) , sum)

  if(start_ABC_year <= total_nyear){
    F_mat[,1:(start_ABC_year-1),] <- faa_mat[,1:(start_ABC_year-1),]
    F_mat[,start_ABC_year:total_nyear,] <- faa_mat[,start_ABC_year:total_nyear,] * exp(x)
  }
  else{
    F_mat <- faa_mat
  }

  ## この時点でもwaa_funを入れる必要がある

  for(t in future_initial_year:total_nyear){
    # 再生産関係から加入を推定するため、０歳以外のSSB計算用の体重と成熟率を更新
    if(is_waa_fun)
      waa_mat[,t,]       <- update_waa_mat(t=t,waa=waa_mat,rand=waa_rand_mat,naa=N_mat,
                                           pars_b0=waa_par_mat[,,"b0"],pars_b1=waa_par_mat[,,"b1"])
#  この時点ではwaa_catchは計算しなくてもよいのでコメントアウト    
#    if(is_waa_catch_fun)
#      waa_catch_mat[,t,] <- update_waa_catch_mat(t=t,waa=waa_catch_mat,rand=waa_catch_rand_mat,naa=N_mat,
#                                                 pars_b0=waa_catch_par_mat[,,"b0"],pars_b1=waa_catch_par_mat[,,"b1"])
    if(is_maa_fun){
#      maa_mat[,t,] <- update_maa_mat(maa=maa_mat[,t,],rand=maa_rand_mat[,t,],naa=N_mat[,t,],
#                                     pars_b0=maa_par_mat[,,"b0"],pars_b1=maa_par_mat[,,"b1"],
#                                     min_value=maa_par_mat[,,"min"],max_value=maa_par_mat[,,"max"])
      maa_mat[,t,] <- update_maa_mat(t=t, maa=maa_mat,rand=maa_rand_mat,naa=N_mat,
                                     pars_b0=maa_par_mat[,,"b0"],pars_b1=maa_par_mat[,,"b1"],
                                     min_value=maa_par_mat[,,"min"],max_value=maa_par_mat[,,"max"])      
    }
    # この時点では加入年齢の尾数は0が入っているのでspawnerにはカウントされない  
    spawner_mat[t,] <- colSums(N_mat[,t,,drop=FALSE] * waa_mat[,t,,drop=FALSE] * maa_mat[,t,,drop=FALSE])
    spawner_mat[t,spawner_mat[t,]<0.0001] <-  0.0001

    # ここで加入尾数を入れる
    if(t>=start_random_rec_year){
      spawn_t <- t-recruit_age
      # 加入を再生産関係からの予測値とする場合
      if(all(N_mat[1,t,]==0)){
        N_mat[1,t,] <- purrr::pmap_dbl(tibble(x=SR_mat[t,,"SR_type"],
                                              ssb=spawner_mat[spawn_t,]*scale_ssb,
                                              a=SR_mat[t,,"a"],b=SR_mat[t,,"b"],gamma=SR_mat[t,,"gamma"]),
                                       function(x,ssb,a,b,gamma){
                                         fun <- list(SRF_HS,SRF_BH,SRF_RI,SRF_SH,SRF_CU,SRF_BHS,SRF_MR)[[x]];
                                         fun(ssb,a,b,gamma)
                                       })*scale_R
        N_mat[1,t,] <- N_mat[1,t,]*exp(SR_mat[t,,"deviance"]) + SR_mat[t,,"intercept"]
      }else{
        # fix_recruitですでに加入尾数が入っていて、自己相関ありの場合
        # make_future_dataの段階では対応するSSBがいくつかわからないので、SSBが計算された段階で
        # 残差を計算しなおす必要がある -> new_deviance
        if(!all(N_mat[1,t,]==0) && all(SR_mat[t-1,,"rho"]>0)){
          rec_predict <- purrr::pmap_dbl(tibble(x=SR_mat[t,,"SR_type"],
                                              ssb=spawner_mat[spawn_t,]*scale_ssb,
                                              a=SR_mat[t,,"a"],b=SR_mat[t,,"b"],gamma=SR_mat[t,,"gamma"]),
                                         function(x,ssb,a,b,gamma){
                                           fun <- list(SRF_HS,SRF_BH,SRF_RI,SRF_SH,SRF_CU,SRF_BHS,SRF_MR)[[x]];
                                           fun(ssb,a,b,gamma)
                                         })*scale_R
          new_deviance <- log(N_mat[1,t,]) - log(rec_predict)
          SR_mat[t,,"deviance"] <- new_deviance

          # t年の残差をもとに、将来予測年のdevianceを置き換える
          if(t<total_nyear){ # replace recruit deviance
            for(t_tmp in t:(total_nyear-1)){
              SR_mat[t_tmp+1, ,"deviance"] <- SR_mat[t_tmp, ,"deviance"]*SR_mat[t_tmp,,"rho"] + SR_mat[t_tmp, ,"rand_resid"]
            }
            # そんで、バイアス補正もする
            SR_mat[(t+1):total_nyear,,"deviance"] <- SR_mat[(t+1):total_nyear,,"deviance"] - SR_mat[(t+1):total_nyear,,"bias_factor"]
          }
        }
      } # close else in [all(N_mat[1,t,]==0)]

      if(is.na(N_mat[1,t,1])) stop("Error: Recruitment cannot be estimated correctly...")
      # 加入が入力されたあとで０歳のSSB計算用の体重と漁獲量計算用の体重を更新する
      if(is_waa_fun)
        waa_mat[1,t,]       <- update_waa_mat(t=t,waa=waa_mat,rand=waa_rand_mat,naa=N_mat,
                                             pars_b0=waa_par_mat[,,"b0"],pars_b1=waa_par_mat[,,"b1"])[1,]
      if(is_waa_catch_fun)
        waa_catch_mat[,t,] <- update_waa_catch_mat(t=t,waa=waa_catch_mat,rand=waa_catch_rand_mat,naa=N_mat,
                                                   pars_b0=waa_catch_par_mat[,,"b0"],pars_b1=waa_catch_par_mat[,,"b1"])
    }

    # 上のspawner_matはその年の加入が入る前に計算されているので、加入が確定した後に計算しなおす(recruit_age>=0の将来の加入計算のために)
    # (recruit_age>=1、t年の加入はt-recruit_age年のSSBから決まるので循環しない)
    # recruit_age==0の場合はt年のSSBからt年の加入が決まるため、加入を含めない値のままにする
    # 最若齢のmaaがゼロの資源では、計算しなおしても値は変わらない
    if(recruit_age > 0){
      spawner_mat[t,] <- colSums(N_mat[,t,,drop=FALSE] * waa_mat[,t,,drop=FALSE] * maa_mat[,t,,drop=FALSE])
      spawner_mat[t,spawner_mat[t,]<0.0001] <-  0.0001
    }

    if(t>=start_ABC_year){
      # harvest control rule
      ssb_tmp <- spawner_mat[cbind(t-HCR_mat[t,,"year_lag"],1:nsim)]
      HCR_realized[t,,"beta_gamma"] <- HCR_function(ssb_tmp, HCR_mat[t,,"Blimit"],
                                                    HCR_mat[t,,"Bban"], HCR_mat[t,,"beta"],allyear_name[t])
      F_mat[,t,] <- sweep(F_mat[,t,],2,HCR_realized[t,,"beta_gamma"],FUN="*")
    }

   if(isTRUE(do_MSE) && t>=start_ABC_year){
     MSE_input_data$input$silent <- TRUE
     # ここでmax_Fの設定を上書きするようにしていたけど、それを廃止
     # MSE_input_dataそのままの設定を使うようにする
#     MSE_input_data$input$max_F <- max_F_MSE
     #     MSE_input_data$input$max_exploitation_rate <- max_exploitation_rate_MSE
     MSE_dummy_data <- safe_call(make_future_data,MSE_input_data$input)$data
     MSE_dummy_data <- MSE_dummy_data %>%
        purrr::list_modify(future_initial_year   = t-2,
                           start_random_rec_year = t-1,
                           start_ABC_year        = t,
                           total_nyear           = t,
                           x                     = 0, # = 1 in normal scale
                           what_return           = "stat",
                           do_MSE                = FALSE,
                           # MSE内の予測では前年TACからの持ち込みはしない（持ち込みは本体の繰越処理で反映される）
                           HCR_TAC_preABC        = NA)
      for(i in 1:nsim){
        #                cat(t,"-",i,"\n")
        MSE_dummy_data$naa_mat[] <-  N_mat[,,i] # true dynamics
        MSE_dummy_data$naa_mat[,(t-1):t,] <-  0 # estiamted as future
        MSE_dummy_data$faa_mat[,1:(t-1),] <-  F_mat[,1:(t-1),i] # we know true F even in future
        MSE_dummy_data$faa_mat[,t,] <-  MSE_input_data$data$faa[,t,i] # alpha in ABC year depends on future SSB
        MSE_dummy_data$waa_mat[] <-  waa_mat[,,i] # in case
        MSE_dummy_data$waa_catch_mat[] <-  waa_catch_mat[,,i] # in case
        MSE_dummy_data$maa_mat[] <-  maa_mat[,,i] # in case
        MSE_dummy_data$M_mat[]   <-  M_mat[,,i] # in case
        # MSEのシミュレーション内では繰越設定はオフにする（自然な条件下でABCがいくつになるか知りたいので。繰越がある場合はこのあとで漁獲量が調整されるので大丈夫）
        MSE_dummy_data$HCR_mat[,,"TAC_reserve_rate"] <- NA
        # 同様にTACの変動の上限設定もオフにする +> オフにしない (2025/05/08変更)
        #MSE_dummy_data$HCR_mat[,,"TAC_upper_CV"] <- NA
        #MSE_dummy_data$HCR_mat[,,"TAC_lower_CV"] <- NA

        # TACどおりに漁獲すると将来予測でも仮定して将来予測する!!
        if(MSE_catch_exact_TAC==TRUE) MSE_dummy_data$HCR_mat[t-1,,"expect_wcatch"] <- HCR_mat[t-1,i,"expect_wcatch"]

        # 漁獲量に上限設定があってそれが厳しい場合に上限を予測値から決定しないといけない
        if(sum(HCR_mat[t,i,"expect_wcatch"]>0)>0) MSE_dummy_data$HCR_mat[t,,"expect_wcatch"] <- HCR_mat[t,i,"expect_wcatch"]

        for(k in 1:MSE_nsim){
          MSE_dummy_data$SR_mat[,k,]  <- SR_mat[,i,]
          MSE_dummy_data$SR_mat[,k,"ssb"]  <- spawner_mat[,i] # true ssb
          MSE_dummy_data$SR_mat[,k,"recruit"]  <- N_mat[1,,i] # true recruit
        }
        # re-calculate past deviance and produce random residual in future
        if(!is.null(MSE_sd) && MSE_sd==0){
          MSE_input_data$input$res_SR$pars$sd[] <- 0
          if(!is.null(MSE_input_data$input$res_SR$regime_pars)) MSE_input_data$input$res_SR$regime_pars$sd[] <- 0
        }
        MSE_dummy_data$SR_mat <-
          set_SR_mat(res_vpa   = NULL, # past deviande is calculated by true ssb
                     res_SR    = MSE_input_data$input$res_SR,
                     SR_mat    = MSE_dummy_data$SR_mat,
                     seed_number=MSE_seed,
                     start_random_rec_year_name = dimnames(naa_mat)[[2]][t-1],
                     recruit_age = recruit_age,
                     scale_ssb=scale_ssb,
                     scale_R  =scale_R,
                     resid_type                 = MSE_input_data$input$resid_type,
                     resample_year_range        = dimnames(naa_mat)[[2]][1]:dimnames(naa_mat)[[2]][t-2],
                     backward_duration          = MSE_input_data$input$backward_duration,
                     bias_correction            = MSE_input_data$input$bias_correction,
                     recruit_intercept          = MSE_input_data$input$recruit_intercept,
                     setting_release            = MSE_input_data$input$setting_release,
                     model_average_option       = MSE_input_data$input$model_average_option,
                     regime_shift_option        = MSE_input_data$input$regime_shift_option,
                     fix_recruit                = MSE_input_data$input$fix_recruit)
        # fix_recruitの年だけ加入を固定する（めんどくさいけど、今後要改善）
        if(!is.null(MSE_input_data$input$fix_recruit)){
          fix_year <- which(allyear_name%in%MSE_input_data$input$fix_recruit$year)
          MSE_dummy_data$naa_mat[1,fix_year,] <- MSE_dummy_data$SR_mat[fix_year,,"recruit"]
        }
        res_tmp <- safe_call(future_vpa_R,MSE_dummy_data) # do future projection
        HCR_mat[t,i,"expect_wcatch"] <- mean(apply(res_tmp$wcaa[,t,],2,sum)) # determine ABC in year t here
        SR_MSE[t,i,"recruit"] <- mean(res_tmp$naa[1,t,])
        SR_MSE[t,i,"ssb"]     <- mean(res_tmp$SR_mat[t,,"ssb"])
        # MSEでなく本来のFで漁獲していたらどうなっていたか
        SR_MSE[t,i,"real_true_catch"] <- catch_equation(N_mat[,t,i],F_mat[,t,i], waa_catch_mat[,t,i], M_mat[,t,i], Pope=Pope,p.pope=p_pope) %>% sum()
        MSE_seed <- MSE_seed+1
      }
   }

    # 漁獲量の変動の上限設定 (MSEありの場合にここをやると設定がかぶるので、do_MSE=FALSEのときのみ)
    if(do_MSE==FALSE && t>=start_ABC_year && has_non_na(HCR_mat[t,,"TAC_upper_CV"])){
      # expect_wcatchが全部空だったらexpect catchを計算して入れる
      if(all(HCR_mat[t,,"expect_wcatch"]==0)){
        HCR_mat[t,,"expect_wcatch"] <- catch_equation(N_mat[,t,],F_mat[,t,],waa_catch_mat[,t,],M_mat[,t,],Pope=Pope,p.pope=p_pope) %>% colSums()
      }
      # CVよりも小さい・大きかったら上限値にexpect_wcatchを置き換える
      HCR_mat[t,, "expect_wcatch"] <-
        set_upper_limit_catch(HCR_realized[t-1,,"wcatch"], HCR_mat[t,,"expect_wcatch"], HCR_mat[t,,"TAC_upper_CV"])
    }

    # 漁獲量の変動の下限設定 (MSEありの場合にここをやると設定がかぶるので、do_MSE=FALSEのときのみ)
    if(do_MSE==FALSE && t>=start_ABC_year && has_non_na(HCR_mat[t,,"TAC_lower_CV"])){
      # expect_wcatchが全部空だったらexpect catchを計算して入れる
      if(all(HCR_mat[t,,"expect_wcatch"]==0)){
        HCR_mat[t,,"expect_wcatch"] <- catch_equation(N_mat[,t,],F_mat[,t,],waa_catch_mat[,t,],M_mat[,t,],Pope=Pope,p.pope=p_pope) %>% colSums()
      }
      HCR_mat[t,, "expect_wcatch"] <-
        set_lower_limit_catch(HCR_realized[t-1,,"wcatch"], HCR_mat[t,,"expect_wcatch"], HCR_mat[t,,"TAC_lower_CV"])
    }
      
    # --- CV設定がある前提の上で繰越・繰入をする (TAC carry over)
    # 振る舞い不変の関数抽出: apply_TAC_carryover (refactor-tac-carryover phase2)
    .carry <- apply_TAC_carryover(HCR_mat, HCR_realized, t, do_MSE, total_nyear,
                                  HCR_reserve_denom, HCR_carry_compound, spawner_mat, SR_MSE,
                                  N_mat, F_mat, waa_catch_mat, M_mat, Pope, p_pope)
    HCR_mat      <- .carry$HCR_mat
    HCR_realized <- .carry$HCR_realized


    # do_MSEの場合，真のABCを見てTACの再調整をする場合
    # 場所がここで良いかはあとで考える．まずは単純なdo_MSEの場合
    # -1だとマイナス方向のみ，1だとプラス方向のみ調整
    if(t>=start_ABC_year && do_MSE==TRUE && !is.na(MSE_TAC_revise)){
      tmp <- ((HCR_mat[t,,"expect_wcatch"] - SR_MSE[t, ,"real_true_catch"]) * MSE_TAC_revise)>0
      HCR_mat[t, tmp ,"expect_wcatch"] <- SR_MSE[t, tmp ,"real_true_catch"]
    }

    # 繰越やいろいろあって，Fからではなく漁獲量（expect_wcatch）からFを決める場合
    if(sum(HCR_mat[t,,"expect_wcatch"])>0){
      F_max_tmp <- apply(faa_mat[,t,],2,max) # betaを乗じる前のもとのfaaを用いる
      # F_mat[,t,]がものすごく小さい値になっている場合、そのままで入れるとFへの乗数が壁に当たる場合があるので最大１で正規化する
      saa.tmp <- sweep(faa_mat[,t,],2,F_max_tmp,FUN="/")
      fix_catch_multiplier <- purrr::map_dbl(which(F_max_tmp>0),
                                             function(x) caa.est.mat(N_mat[,t,x],saa.tmp[,x],#F_mat[,t,x],#saa.tmp[,x],
                                                                     waa_catch_mat[,t,x],M_mat[,t,x],
                                                                     HCR_mat[t,x,"expect_wcatch"],
                                                                     max_exploitation_rate=max_exploitation_rate,
                                                                     max_F=max_F,
                                                                     Pope=Pope,p.pope=p_pope)$x)
      F_mat[,t,which(F_max_tmp>0)] <- sweep(saa.tmp[,which(F_max_tmp>0)],2, fix_catch_multiplier, FUN="*")
      # HCR_realized[,,"beta_gamma"]にはすでに0.8とかの値が入っているので、それに乗じると2回0.8を掛けることになるので修正
      # (プロットのみに影響し、計算には影響しない修正)
      # expect_wcatchのほうにbeta, gammaの要素は入っている
      HCR_realized[t,which(F_max_tmp>0),"beta_gamma"] <- #HCR_realized[t,which(F_max_tmp>0),"beta_gamma"] * 
          fix_catch_multiplier / F_max_tmp[which(F_max_tmp>0)]
    }

    if(t<total_nyear){
      # forward calculation
      for(iage in 1:(plus_age-1)) {
        N_mat[iage+1,t+1,] <- N_mat[iage,t,]*exp(-M_mat[iage,t,]-F_mat[iage,t,])
      }
      if(plus_group == TRUE){
        N_mat[plus_age,t+1,] <- N_mat[plus_age,t+1,] + N_mat[plus_age,t,]*exp(-M_mat[plus_age,t,]-F_mat[plus_age,t,])
      }
      #      N_mat[-1,t+1,] <- N_mat[-1,t+1,]  * t(exp(SR_mat[t,,str_c("rand",(2:plus_age))]))
      N_mat[2:plus_age,t+1,] <- N_mat[2:plus_age,t+1,]  * t(exp(SR_mat[t,,str_c("rand",(2:plus_age))]))      
    }
    HCR_realized[t,,"wcatch"] <- catch_equation(N_mat[,t,],F_mat[,t,],waa_catch_mat[,t,],M_mat[,t,],Pope=Pope,p.pope=p_pope) %>% colSums()

    # 管理開始年の前年: 実際のTACとその年の漁獲量の差を管理開始年に持ち込む（simごと）
    # 正(取り残し)なら繰り越し、負(TAC超過)なら繰り入れ（管理開始年のABCから差し引く）
    if(use_TAC_preABC && t==start_ABC_year-1){
      carry_in <- HCR_TAC_preABC$TAC - HCR_realized[t,,"wcatch"]
      # 上限（前年のTAC × max_rate）があれば、繰り越し・繰り入れとも絶対値でそこまで（max_rate省略時はNULLで上限なし）
      if(has_non_na(HCR_TAC_preABC$max_rate)){
        carry_limit <- HCR_TAC_preABC$TAC * HCR_TAC_preABC$max_rate
        carry_in <- pmax(pmin(carry_in, carry_limit), -carry_limit)
      }
      HCR_realized[t+1,,"reserved_catch"] <- carry_in
    }
  }

  if(Pope==1){
    wcaa_mat <- N_mat*(1-exp(-F_mat))*exp(-M_mat*p_pope) * waa_catch_mat
  }
  else{
    wcaa_mat <- N_mat*(1-exp(-F_mat-M_mat))*F_mat/(F_mat+M_mat) * waa_catch_mat
  }
  HCR_realized[,,"wcatch"] <- apply(wcaa_mat,c(2,3),sum)

  if(isTRUE(do_MSE)){
    F_pseudo_mat <- MSE_input_data$data$faa
    beta_gamma <- HCR_function(spawner_mat,
                              MSE_input_data$data$HCR_mat[,,"Blimit"],
                              MSE_input_data$data$HCR_mat[,,"Bban"],
                              MSE_input_data$data$HCR_mat[,,"beta"],
                              allyear_name[t])
    F_pseudo_mat[] <- sweep(F_pseudo_mat,c(2,3),beta_gamma,FUN="*")

    if(Pope==1){
      wcaa_tmp <- N_mat*(1-exp(-F_pseudo_mat))*exp(-M_mat*p_pope) * waa_catch_mat
    }
    else{
      wcaa_tmp <- N_mat*(1-exp(-F_pseudo_mat-M_mat))*F_pseudo_mat/
        (F_pseudo_mat+M_mat) * waa_catch_mat
    }
    SR_MSE[,,"pseudo_true_catch"] <- apply(wcaa_tmp, c(2,3), sum)
  }

  if(objective<2){
    last_catch <- colSums(wcaa_mat[,total_nyear,])
    if(obj_stat==0) obj <- mean(last_catch)
    if(obj_stat==1) obj <- geomean(last_catch)
    if(obj_stat==2) obj <- median(last_catch) #2024/11/05 西嶋追加
  }
  else{
    if(obj_stat==0) obj <- mean(spawner_mat[total_nyear,])
    if(obj_stat==1) obj <- geomean(spawner_mat[total_nyear,])
    if(obj_stat==2) obj <- median(spawner_mat[total_nyear,])
  }


  {if(objective==0) obj <- -log(obj) # MSY case
    else{
      obj <- (log(obj/obj_value))^2 # PGY, B0% case
    }
  }

  if(what_return=="obj")  return(obj)
  if(what_return=="stat"){
    tmb_data$SR_mat[,,"ssb"]  <- spawner_mat
    tmb_data$SR_mat[,,"recruit"]   <- N_mat[1,,]
    tmb_data$SR_mat[,,"biomass"]   <- apply(N_mat*waa_mat,c(2,3),sum)
    tmb_data$SR_mat[,,"cbiomass"]  <- apply(N_mat*waa_catch_mat,c(2,3),sum)
    res <- list(naa=N_mat, wcaa=wcaa_mat, faa=F_mat, SR_mat=tmb_data$SR_mat,maa=maa_mat,M=M_mat,
                HCR_mat=HCR_mat,HCR_realized=HCR_realized,multi=exp(x),waa=waa_mat, waa_catch_mat=waa_catch_mat)
    if(isTRUE(do_MSE)) res$SR_MSE <- SR_MSE
    return(res)
  }

}

# utility functions for stock recruitment relationship ----

#'
#' 将来予測用の再生産関係の設定を行う関数
#'
#' 再生産関係をres_SRで与えると、res_vpaを見ながら残差を再計算したのち、start_random_rec_year_name以降の加入のdeviationを計算しSR_mat[,,"deviance"]に入れる。
#'
#' @param res_vpa VPAの推定結果
#' @param res_SR 再生産関係の推定結果
#' @param SR_mat 将来予測用の再生産関係パラメータが格納する３次元行列
#' @param seed_number シード番号
#' @param start_random_rec_year_name ランダム加入を仮定する最初の年
#' @param resid_type 残差の発生パターン；対数正規分布は"lognormal"、単純リサンプリングは"resampling"、backward-resamplingは"backward"
#' @param resample_year_range "resampling", "backward"で有効。年の範囲を入れると、対象とした年の範囲で計算される残差を用いる。
#' @param backward_duration "backward"の場合、何年で１ブロックとするか。"backward"で有効。デフォルトは5 。
#' @param model_average_option model averagingをする場合のオプション. SR_matのlistとweightをlist形式で入れる(list(SR_list=list(res_SR1,res_SR2),weight=c(0.5,0.5))). 上で設定されたres_SRは使われない.
#' @param regime_shift_option レジームシフトを仮定する場合のオプション. この場合, res_SRにはfit.SRregimeの結果オブジェクトを入れる. オプションの設定は list(future_regime=将来のregimeの仮定。keyで指定された番号を入れる)
#' @param setting_release 詳細はmake_future_dataへ
#'
#' @export
#' @encoding UTF-8

set_SR_mat <- function(res_vpa=NULL,
                       start_random_rec_year_name,
                       SR_mat,
                       res_SR,
                       seed_number,
                       resid_type="lognormal",
                       bias_correction=TRUE,
                       resample_year_range=NA,
                       backward_duration=5,
                       recruit_intercept=0,
                       setting_release=NULL,
                       recruit_age=0,
                       scale_ssb=1,
                       scale_R=1,
                       model_average_option=NULL,
                       regime_shift_option=NULL,
                       fix_recruit=NULL,
                       more_process_error=NA
){

  nsim <- dim(SR_mat)[[2]]
  allyear_name <- dimnames(SR_mat)[[1]]
  start_random_rec_year  <- which(allyear_name==start_random_rec_year_name)
  random_rec_year_period <- (start_random_rec_year):length(allyear_name)

  # check arguments in fix_recruit
  assertthat::assert_that(sum(!fix_recruit$year %in% allyear_name)==0)
  if(!resid_type%in%c("lognormal","resample","backward")) stop("resid_type is invalid.")

  if(!is.null(model_average_option)){
    weight <- arrange_weight(model_average_option$weight,nsim)
    SR_mat <- average_SR_mat(res_vpa     = res_vpa,
                             res_SR_list = model_average_option$SR_list,
                             range_list  = weight,
                             SR_mat      = SR_mat,
                             seed_number = seed_number+1,
                             start_random_rec_year_name=start_random_rec_year_name,
                             resid_type  = resid_type,
                             recruit_intercept=recruit_intercept,
                             resample_year_range=resample_year_range,
                             recruit_age = recruit_age,
                             regime_shift_option = regime_shift_option,
                             bias_correction = bias_correction
    )
  }

  if(is.null(model_average_option)){
    # define SR function
    if(res_SR$input$SR=="HS"){
      SR_mat[,,"SR_type"] <- 1
      SRF <- SRF_HS
    }
    if(res_SR$input$SR=="BH"){
      SR_mat[,,"SR_type"] <- 2
      SRF <- SRF_BH
    }
    if(res_SR$input$SR=="RI"){
      SR_mat[,,"SR_type"] <- 3
      SRF <- SRF_RI
    }
    if(res_SR$input$SR=="Shepherd" | res_SR$input$SR=="SH"){
      SR_mat[,,"SR_type"] <- 4
      SRF <- SRF_SH
    }
    if(res_SR$input$SR=="Cushing" | res_SR$input$SR=="CU"){
      SR_mat[,,"SR_type"] <- 5
      SRF <- SRF_CU
    }
    if(res_SR$input$SR=="BHS"){
      SR_mat[,,"SR_type"] <- 6
      SRF <- SRF_BHS
    }

    if(res_SR$input$SR=="Mesnil" | res_SR$input$SR=="MR"){
      SR_mat[,,"SR_type"] <- 7
      SRF <- SRF_MR
    }

    # define SR parameter
    if(is.null(regime_shift_option)){ # when no-regime shift
      SR_mat[,,"a"] <- res_SR$pars$a
      SR_mat[,,"b"] <- res_SR$pars$b
      SR_mat[,,"sd"] <- res_SR$pars$sd
    }
    else{ # when regime_shift
      regime_data <- res_SR$regime_resid %>%
        left_join(res_SR$regime_pars, by="regime") %>%
        bind_cols(res_SR$input$SRdata)
      SR_mat[as.character(regime_data$year),,"a"] <- regime_data$a
      SR_mat[as.character(regime_data$year),,"b"] <- regime_data$b
      SR_mat[as.character(regime_data$year),,"sd"] <- regime_data$sd
      future_regime_par <- res_SR$regime_pars %>% dplyr::filter(regime==regime_shift_option$future_regime)
      SR_mat[random_rec_year_period,,"a"] <- future_regime_par$a
      SR_mat[random_rec_year_period,,"b"] <- future_regime_par$b
      SR_mat[random_rec_year_period,,"sd"] <- future_regime_par$sd

      # どのレジームに属するか明示的に指定されないケースが出てくる。
      # そういう場合は将来予測のレジームのパラメータを使うようにする→要改善
      missing_year <- which(!(1:dim(SR_mat)[[1]] %in% c(which(allyear_name %in% as.character(regime_data$year)),random_rec_year_period)))

      if(length(missing_year)>0){
        SR_mat[missing_year,,"a"] <- future_regime_par$a
        SR_mat[missing_year,,"b"] <- future_regime_par$b
        SR_mat[missing_year,,"sd"] <- future_regime_par$sd
      }

      res_SR$pars$rho <- 0
    }

    # set gamma parameter (暫定. regimeありでもなしでも同じgammaがinput$gammaで与えられている場合の特殊ケース)
    SR_mat[,,"gamma"] <- ifelse(!is.null(res_SR$input$gamma), res_SR$input$gamma, NA)
#    if(res_SR$input$SR!="Shepherd"&&res_SR$input$SR!="SH") SR_mat[,,"gamma"] <- NA

    SR_mat[,,"rho"] <- res_SR$pars$rho
    SR_mat[random_rec_year_period,,"intercept"] <- recruit_intercept # future intercept

    # ここ大事なところ。res_vpaが別に与えられている（VPA結果が更新されている）場合には、SR_matのssbとRについても更新された値に置き換える。過去の加入の残差はここで計算するため、将来の自己相関を計算したりするときに影響する
    if(!is.null(res_vpa)){
      SR_mat[1:(start_random_rec_year-1),,"ssb"] <- as.numeric(colSums(res_vpa$ssb,na.rm=TRUE))[1:(start_random_rec_year-1)]
      SR_mat[1:(start_random_rec_year-1),,"recruit"] <- as.numeric(res_vpa$naa[1,1:(start_random_rec_year-1)])
    }

    ## 放流関連の設定. res_SRとres_vpaのどちらの情報を使うかまず判断する
    data_SR_release <- res_SR$input$SRdata
    if(!is.null(res_vpa)){
      if(!is.null(setting_release) && is.null(setting_release$data_source) ||
           (!is.null(setting_release) && setting_release$data_source=="VPA")){
        data_SR_release <- get.SRdata(res_vpa)
      }}

    # 過去データの入力
    if("release" %in% str_sub(names(data_SR_release),1,7))
      if("release_alive" %in% names(data_SR_release)) SR_mat[as.character(data_SR_release$year),,"intercept"] <- data_SR_release$release_alive
      if("release" %in% names(data_SR_release)) SR_mat[as.character(data_SR_release$year),,"intercept"] <- data_SR_release$release

    ## 未来の放流関連の設定
    if(!is.null(setting_release)){
      assert_that(!is.null(data_SR_release$release_ratealive), TRUE)
      assert_that(!is.null(data_SR_release$release_alive),     TRUE)
      assert_that(ncol(setting_release$number)<3 , TRUE)
      assert_that(ncol(setting_release$rate  )==1, TRUE)

      tmp <- SR_mat[random_rec_year_period,,"intercept"]
      # for value_average
      if(ncol(setting_release$number)==1){ # yearとvalueの両方が入っているか・いないか
        if("year" %in% colnames(setting_release$number)){
          tmp[] <- data_SR_release %>%
            dplyr::filter(year %in% setting_release$number$year) %>%
            select(release_all) %>% unlist() %>% mean(na.rm=TRUE)
        }
        if("value" %in% colnames(setting_release$number)){
          tmp[] <- mean(setting_release$number$value, na.rm=TRUE)
        }
      }else{
        # exclude data without random-recruitment assumption
        setting_release$number <- setting_release$number %>%
            dplyr::filter(year>=start_random_rec_year_name)
        tmp[dimnames(tmp)[[1]] %in% setting_release$number$year,] <- setting_release$number$value[setting_release$number$year %in% dimnames(tmp)[[1]]]
      }

      if(!is.null(setting_release$rate$year)){
        rate_value <- data_SR_release %>%
            dplyr::filter(year %in% setting_release$number$year) %>%
            select(release_ratealive) %>% unlist()
      }
      else{
        rate_value <- setting_release$rate$value
      }
      tmp[] <- tmp[] * sample(rate_value, dim(tmp)[[1]] * dim(tmp)[[2]], replace=TRUE)

      SR_mat[random_rec_year_period,,"intercept"] <- tmp
    }

    recruit_range <- (recruit_age+1):(start_random_rec_year-1)
    ssb_range     <- 1:(start_random_rec_year-1-recruit_age)

    # re-culcurate past recruitment deviation
    # intercept=release fish
    SR_mat[recruit_range,,"deviance"] <- SR_mat[recruit_range,,"rand_resid"] <-
        log(SR_mat[recruit_range,,"recruit"]-SR_mat[recruit_range,,"intercept"]) -
        log(scale_R*SRF(SR_mat[ssb_range,,"ssb"]*scale_ssb,SR_mat[recruit_range,,"a"],SR_mat[recruit_range,,"b"],SR_mat[recruit_range,,"gamma"]))

      # define future recruitment deviation
      set.seed(seed_number)

      if(resid_type=="lognormal"){
        if(isTRUE(bias_correction)){
          #            sd_with_AR <- sqrt(res_SR$pars$sd^2/(1-res_SR$pars$rho^2))
          #            bias_factor <- 0.5* sd_with_AR^2
          sd_with_AR <- sqrt(SR_mat[,,"sd"]^2/(1-SR_mat[,,"rho"]^2))
          SR_mat[,,"bias_factor"] <- 0.5 * sd_with_AR^2
          SR_mat[-random_rec_year_period,,"bias_factor"] <- 0
        }
        else{
          #            bias_factor <- 0
          SR_mat[,,"bias_factor"] <- 0
        }

        tmp_SR <- t(SR_mat[random_rec_year_period,,"rand_resid"])
        tmp_SR[] <- rnorm(nsim*length(random_rec_year_period), mean=0,
                          sd=t(SR_mat[random_rec_year_period,,"sd"]))
        SR_mat[random_rec_year_period,,"rand_resid"] <- t(tmp_SR)

        for(t in random_rec_year_period){
          SR_mat[t, ,"deviance"] <- SR_mat[t-1, ,"deviance"]*SR_mat[t,,"rho"] + SR_mat[t, ,"rand_resid"]
        }
        SR_mat[random_rec_year_period,,"deviance"] <- SR_mat[random_rec_year_period,,"deviance"] - SR_mat[random_rec_year_period,,"bias_factor"]
      }

      if(resid_type=="resample" | resid_type=="backward"){
        # 推定された残差をそのまま使う
        #if(resample_year_range==0){
        #  resample_year_range <- sort(res_SR$input$SRdata$year[res_SR$input$w==1])
        #}

        sampled_residual <- SR_mat[as.character(resample_year_range),,"rand_resid"]
        if(isTRUE(bias_correction)){
          #            bias_factor <- log(colMeans(exp(sampled_residual)))
          SR_mat[random_rec_year_period,,"bias_factor"] <- rep(log(colMeans(exp(sampled_residual))),
                                                               each=length(random_rec_year_period))
        }
        else{
          #            bias_factor <- rep(0,ncol(sampled_residual))
          SR_mat[random_rec_year_period,,"bias_factor"] <- 0
        }
        for(i in 1:ncol(sampled_residual)){
          if(resid_type=="resample"){
            SR_mat[random_rec_year_period,i,"rand_resid"] <- sample(sampled_residual[,i], length(random_rec_year_period), replace=TRUE)
          }
          if(resid_type=="backward"){
            SR_mat[random_rec_year_period,i,"rand_resid"] <- sample_backward(sampled_residual[,i], length(random_rec_year_period), backward_duration)
          }
          SR_mat[random_rec_year_period,i,"deviance"] <- SR_mat[random_rec_year_period,i,"rand_resid"]-SR_mat[random_rec_year_period,i,"bias_factor"]
        }
      }
  }

  # when fix recruitment
  if(!is.null(fix_recruit)){
    if(!is.list(fix_recruit$rec)){
      # scalar
      SR_mat[as.character(fix_recruit$year),,"recruit"] <- fix_recruit$rec
    }
    else{
      # vector
      for(i in seq_len(length(fix_recruit$year))){
        if(length(fix_recruit$rec[[i]])!=dim(SR_mat)[[2]]) stop("invalid length of recruit")
        SR_mat[as.character(fix_recruit$year[i]),,"recruit"] <- as.numeric(unlist(fix_recruit$rec[i]))

      }
    }
  }

    if(!is.na(more_process_error[1])){
      col_rand <- which(!is.na(str_match(dimnames(SR_mat)$par,"rand")))[-1]
      for(k in 1:length(more_process_error)){
        # 1歳以上のプロセス誤差はランダム加入がおこる１年前の前進計算からかかるようにする
        # 加入尾数を計算する前に１歳以上の尾数は前進計算により計算されていないといけないためこのような設定になる
        random_rec_year_period2 <- c(min(random_rec_year_period)-1,random_rec_year_period)
        tmp_SR <- t(SR_mat[random_rec_year_period2,,col_rand[k]])
        tmp_SR[] <- rnorm(nsim*length(random_rec_year_period2),
                        mean=0,
                        sd=more_process_error[k])
        SR_mat[random_rec_year_period2,,col_rand[k]] <- t(tmp_SR)
    }
  }

  return(SR_mat)
}

#' @export
SRF_HS <- function(x,a,b,gamma){
    ifelse(x>b,b*a,x*a)
}

#' @export
SRF_BH <- function(x,a,b,gamma){
    a*x/(1+b*x)
}

#' @export
SRF_RI <- function(x,a,b,gamma){
    a*x*exp(-b*x)
}

#' @export
SRF_SH <- function(x,a,b,gamma){
    a*x/(1+(b*x)^gamma)
}

#' @export
SRF_CU <- function(x,a,b,gamma){
    a*x^b
}

#' @export
SRF_BHS <- function(x,a,b,gamma){
    res <- ifelse(x < b, a*b*(x/b)^{1-((x)/b)^gamma}, a*b)
    return(res)
}

#' @export
SRF_MR <- function(x,a,b,gamma) 0.5*a*(x+sqrt(b^2+gamma^2/4)-sqrt((x-b)^2+gamma^2/4))

#'
#' 将来予測用の三次元行列（年齢×年×シミュレーション）を与えられたら, pars.yearで指定された期間のパラメータを平均するか、parで指定されたパラメータを、year_replace_future以降の年で置き換える
#'
#' @param d3_mat 将来予測用の３次元行列
#' @param pars 置き換えるべき生物パラメータ
#' @param pars.year この期間の生物パラメータを平均して、将来のパラメータとする
#' @param year_replace_future 生物パラメータを置き換える"最初の"年
#' @param specific_value 特定の年をそこで指定されている値に置き換える
#' @param rand pars.yearの期間のパラメータをランダムサンプリングする
#' @encoding UTF-8
#' @export
#'

make_array <- function(d3_mat, pars, pars.year, year_replace_future, specific_value=NA, rand=FALSE, rand_seed=NULL){
  assertthat::assert_that(length(year_replace_future)==1)

  if(length(dim(pars))==3){
    d3_mat <- pars
  }
  else{
    years <- dimnames(d3_mat)[[2]]
    if(length(which(year_replace_future==years))>0){
      tmp_year <- which(year_replace_future==years):length(years)
      if(is.null(pars)){
        past_data <- d3_mat[,years%in%pars.year,,drop=FALSE]
        new_data <- d3_mat[,tmp_year,, drop=FALSE]
        if(rand==TRUE) set.seed(rand_seed)      
      
        #pars.future <- rowMeans(d3_mat[,years%in%pars.year,1,drop=FALSE])
        for(k in 1:dim(past_data)[[1]]){
          for(kk in 1:dim(past_data)[[3]]){
            if(rand==FALSE)  new_data[k,,kk] <- mean(past_data[k,,kk])
            if(rand==TRUE)  new_data[k,,kk] <- sample(x=past_data[k,,kk], size=length(new_data[k,,kk]), replace=TRUE)
          }            
        }
        pars.future <- new_data
      }
      else{
        if(length(pars)==dim(d3_mat)[[1]]) pars.future <- pars
        else stop("length of parameter is different from what is expected.")
      }
      d3_mat[,tmp_year,] <- pars.future
      if(sum(year_replace_future==years)==0) stop("year_replace_future is invalid.")
    }
  }

  if(is_tibble(specific_value[1])){
    assertthat::assert_that(nrow(specific_value)==dim(d3_mat)[[1]])
    d3_mat[,colnames(specific_value),] <- as.matrix(specific_value)
  }
  return(d3_mat)
}

#'
#' モデルのAICから計算される重みに応じて、複数のモデルからシミュレーション結果を抜き出す
#'
#' @param weight 複数モデルのAkaike weightのベクトル
#' @param nsim シミュレーション回数
#' @export
arrange_weight <- function(weight, nsim){
  weight <- weight / sum(weight)
  weight <- round(cumsum(weight) * nsim)
  weight2 <- c(1,weight[-length(weight)]+1)
  purrr::map(seq_len(length(weight)),function(x) weight2[x]:weight[x])
}

#'
#' モデル平均的な再生産関係を与える
#'
#' @param res_vpa VPAの推定結果
#' @param res_SR_list 再生産関係の推定結果のリスト
#' @param range_list
#' @param SR_mat 将来予測用の再生産関係パラメータを格納する３次元行列
#' @param seed_number シード番号
#' @param start_random_rec_year_name ランダム加入を仮定する最初の年
#' @param resid_type 残差の発生パターン；対数正規分布は"lognormal"、単純リサンプリングは"resampling"
#' @param resample_year_range 0の場合、推定に使ったデータから計算される残差を用いる。年の範囲を入れると、対象とした年の範囲で計算される残差を用いる
#'
#' @export
#' @encoding UTF-8

average_SR_mat <- function(res_vpa,
                           res_SR_list,
                           range_list=list(1:500,501:1000),
                           SR_mat,
                           seed_number,
                           start_random_rec_year_name,
                           recruit_age,
                           resid_type="lognormal",
                           resample_year_range=0,
                           regime_shift_option=NULL,
                           recruit_intercept=0,
                           bias_correction=TRUE){

  allyear_name <- dimnames(SR_mat)[[1]]
  start_random_rec_year  <- which(allyear_name==start_random_rec_year_name)
  random_rec_year_period <- (start_random_rec_year):length(allyear_name)

  for(i in seq_len(length(res_SR_list))){
    SR_mat_tmp <- set_SR_mat(res_vpa=res_vpa,
                             start_random_rec_year_name,
                             SR_mat=SR_mat,
                             res_SR=res_SR_list[[i]],
                             seed_number=seed_number+i,
                             resid_type=resid_type,
                             resample_year_range=resample_year_range,
                             recruit_age=recruit_age,
                             recruit_intercept=recruit_intercept,
                             bias_correction=bias_correction,
                             regime_shift_option=regime_shift_option)
    SR_mat[,as.character(range_list[[i]]),] <-
      SR_mat_tmp[,range_list[[i]],]
  }

  return(SR_mat)
}

#' 過去にさかのぼってブロックサンプリングをおこなう
#'
#' @param residual リサンプリングする残差
#' @param n 将来にわたって何年分のリサンプリング残差を作るか
#' @param duration 1ブロックの年の長さ
#'
#' @exmaples
#'
#' set.seed(1)
#' res <- sample_backward(rep(1:5,each=5), 30, 5)
#' apply(matrix(res,5,6),2,min)
#'
#' @export
#' @encoding UTF-8
#'

sample_backward <- function(residual, n, duration){
  residual_rev <- rev(residual)
  nblock <- floor(length(residual_rev)/duration)
  block <- (1:(nblock))*(duration)
  block2 <- block-(duration)+1
  block[length(block)] <- length(residual_rev)
  block.list <- purrr::map(seq_len(length(block)),function(x) residual_rev[block2[x]:block[x]])
  # calculate sampling probability in the case of tail block (different length)
  block.probability <- sapply(block.list,length)
  block.probability <- block.probability/sum(block.probability)
  resid_future <- ceiling(1:n/duration)
  resid_future <- ifelse(resid_future>nblock,nblock,resid_future)

  for(i in 1:n){
    # block is resampled according to the data length of each block
    if(i%%duration==1){
      block_select <- sample(x=1:resid_future[i],size=1,prob=block.probability[1:resid_future[i]])
    }
    # iごとに指定されたブロックをリサンプリング＝重複あり
    resid_future[i] <- sample(x=block.list[[block_select]],size=1)
  }
  return(resid_future)
}


#' @export
print.myarray <- function(x) cat("array :", dim(x),"\n")


# utility functions for other parts -----

#'
#' @export
#' @encoding UTF-8

naming_adreport <- function(tmb_data, ad_report){
  #    ssb <- ad_report$spawner_mat
  wcaa <- ad_report$catch_mat
  naa <- ad_report$N_mat
  faa <- ad_report$F_mat
  dimnames(wcaa) <- dimnames(naa) <- dimnames(faa) <-
    dimnames(tmb_data$naa)

  HCR_realized <- array(0, dim=c(dim(tmb_data$naa)[2], dim(tmb_data$naa)[3], 3))
  dimnames(HCR_realized) <- list(dimnames(tmb_data$naa)[[2]], dimnames(tmb_data$naa)[[3]], c("beta_gamma","wcatch","Fratio"))

  class(wcaa) <- class(naa) <- class(faa) <- class(HCR_realized) <- "myarray"


  tmb_data$SR_mat[,,"ssb"] <- ad_report$spawner_mat
  tmb_data$SR_mat[,,"recruit"] <- ad_report$N_mat[1,,]

  return(list(wcaa=wcaa, naa=naa, faa=faa,
              SR_mat        = tmb_data$SR_mat,
              HCR_mat       = tmb_data$HCR_mat,
              HCR_realized  = HCR_realized,
              waa           = tmb_data$waa_mat,
              waa_catch_mat = tmb_data$waa_catch_mat))
}


#'
#' @export
#' @encoding UTF-8

trace_future <- function(tmb_data,
                         trace.multi=c(seq(from=0,to=0.9,by=0.1),1,
                                       seq(from=1.1,to=2,by=0.1),3:5,7,20,100),
                         ncore=0){
  #    R_obj_fun <- function(x, tmb_data, what_return="obj"){
  #        tmb_data$x <- x
  #        tmb_data$what_return <- what_return
  #        obj <- do.call(future_vpa_R, tmb_data)
  #        return(obj)
  #    }

  if(ncore==0){
    trace <- purrr::map_dfr(trace.multi, function(x)
      #       R_obj_fun(x=x, tmb_data = tmb_data, what_return="stat") %>%
      future_vpa(tmb_data,
                 optim_method="none",
                 multi_init=x,
                 multi_lower=x,
                 multi_upper=x) %>%
        get.stat(use_new_output=TRUE) %>% as_tibble())
  }
  else{
    library(foreach)
    #        library(doParallel)
    cl <- parallel::makeCluster(ncore, type="FORK")
    doParallel::registerDoParallel(cl)
    trace <- foreach::foreach(x=trace.multi,.combine="rbind")%dopar%{
      future_vpa(tmb_data,
                 optim_method="none",
                 multi_init=x,
                 multi_lower=x,
                 multi_upper=x) %>%
        get.stat(use_new_output=TRUE) %>% as_tibble()
    }
    parallel::stopCluster(cl)
  }

  return(trace)
}

#'
#' @import glue
#' @export
#' @encoding UTF-8

get_summary_stat <- function(all.stat,obj_stat="mean"){

  select_columns_by_stat <- function(data, obj_stat) {
    # 選択する列名を動的に生成
    cols <- c(
      "RP_name",
      glue::glue("ssb.{obj_stat}"),
      "SSB2SSB0",
      glue::glue("biom.{obj_stat}"),
      glue::glue("cbiom.{obj_stat}"),
      glue::glue("U.{obj_stat}"),
      glue::glue("catch.{obj_stat}"),
      "catch.CV",
      "Fref2Fcurrent"
    )

    # 選択した列を返す
    data %>%
      select(all_of(cols))
  }

  sumvalue <- all.stat %>% as_tibble %>%
    mutate(SSB2SSB0=case_when(obj_stat=="mean" ~ all.stat$ssb.mean/all.stat$ssb.mean[2],
                              obj_stat=="median" ~ all.stat$ssb.median/all.stat$ssb.median[2],
                              obj_stat=="geomean" ~ all.stat$ssb.geomean/all.stat$ssb.geomean[2])
    )
           # %>% select(RP_name,ssb.mean,SSB2SSB0,biom.mean,cbiom.mean, U.mean,catch.mean,catch.CV,Fref2Fcurrent)

  sumvalue <- select_columns_by_stat(sumvalue,obj_stat=obj_stat)
  colnames(sumvalue) <- c("RP_name","SSB","SSB2SSB0","B","cB","U","Catch","Catch.CV","Fref/Fcur")

  sumvalue <- bind_cols(sumvalue,all.stat[,substr(colnames(all.stat),1,1)=="F"])

  sumvalue$RP.definition <- NA
  sumvalue$RP.definition[sumvalue$RP_name=="MSY"]           <- "Btarget0"
  sumvalue$RP.definition[sumvalue$RP_name=="PGY_0.6_lower"] <- "Blimit0"
  sumvalue$RP.definition[sumvalue$RP_name=="PGY_0.1_lower"] <- "Bban0"
  sumvalue <- sumvalue %>% select(1,ncol(sumvalue),2:(ncol(sumvalue)-1))

  Fvector <- select(sumvalue,num_range("F",0:40))

  #    sumvalue$perSPR <- NA
  #    for(i in 1:nrow(Fvector)){
  #        sumvalue$perSPR[i] <- calc_perspr(input.list[[1]],Fvector[i,])
  #    }

  tibble::lst(sumvalue,Fvector)

}

#'
#' @export
#' @encoding UTF-8

format_to_old_future <- function(fout){
  fout_old <- fout[c("naa","faa","multi","input","waa")]
  #    fout_old$waa       <- fout$input$tmb_data$waa_mat
  fout_old$waa.catch <- fout$waa_catch_mat
  if(!is.null(fout$maa)){
      fout_old$maa       <- fout$maa #input$tmb_data$maa_mat
  }else{
      fout_old$maa       <- fout$input$tmb_data$maa_mat
  }
  fout_old$M         <- fout$input$tmb_data$M_mat
  fout_old$vssb      <- apply(fout$naa * fout_old$waa * fout_old$maa, c(2,3), sum, na.rm=TRUE)
  fout_old$vbiom_catch <- apply(fout$naa * fout_old$waa.catch, c(2,3),sum, na.rm=TRUE)
  fout_old$vbiom     <- apply(fout$naa * fout_old$waa, c(2,3),sum, na.rm=TRUE)
  fout_old$vwcaa     <- apply(fout$wcaa,c(2,3),sum, na.rm=TRUE)
  if(max(dim(fout$faa)[[2]]) >= fout$input$tmb_data$start_ABC_year){
    fout_old$currentF  <- fout$faa[,fout$input$tmb_data$start_ABC_year-1,1] # ほんとはここは1ではいけないがとりあえず。。。
    fout_old$futureF   <- fout$faa[,fout$input$tmb_data$start_ABC_year,1]
  }
  else{
    fout_old$currentF  <- fout$faa[,dim(fout$faa)[[2]],1]
    fout_old$currentF  <- fout$faa[,dim(fout$faa)[[2]],1]    
  }
  fout_old$finalmeanF<- fout$faa[,dim(fout$faa)[[2]],] %>% apply(1,mean) # newly define
  fout_old$caa       <- fout$wcaa/fout_old$waa
  fout_old$multi     <- fout$multi
  fout_old$recruit   <- fout$SR_mat[,,"recruit"]
  if(!is.null(fout$HCR_realized)){
      fout_old$beta_gamma     <- fout$HCR_realized[,,"beta_gamma"]
      fout_old$alpha     <- fout$HCR_realized[,,"beta_gamma"]
      fout_old$Fratio     <- fout$HCR_realized[,,"Fratio"]
  }
  else{
    fout_old$beta_gamma     <- fout$HCR_mat[,,"beta_gamma"]
      fout_old$alpha     <- fout$HCR_mat[,,"beta_gamma"]
      fout_old$Fratio     <- fout$HCR_mat[,,"Fratio"]
  }
  fout_old$wcaa <- fout$wcaa
  return(fout_old)
}


#'
#' do.callのsafe版
#'
#' do.callで与えたリストの中にfuncで定義されていないものが混じっていた場合に、実際にdo.callを呼び出す前にerorrを吐いて関数をストップさせる。非常に大きいオブジェクトを与えていながらdo.callで上記の場面でエラーが出ると、デバッグモードで長時間Rがフリーズするのを避けるため。force=TRUEにすると、func内で定義されていない引数はリストから除外してdo.callを実行する.
#'
#' @export
#' @encoding UTF-8

safe_call <- function(func,args,force=FALSE,...){
  argname <- names(formals(func))
  check_argument <- names(args) %in% argname

  # make_future_dataでの引数追加への対応
  is_make_future_data <- sum("start_random_rec_year_name"==names(args))
  if(is_make_future_data){ # あとから追加された引数のリスト
    non_defined_arg <- names(args)[check_argument==FALSE]
    if("maa_fun" %in% non_defined_arg) args$maa_fun <- FALSE
    if("waa_catch_fun" %in% non_defined_arg) args$waa_catch_fun <- FALSE
    if("start_waacatchfun_year_name" %in% non_defined_arg) args$start_waacatchfun_year_name <- args$start_biopar_year
    if("waa_fun_name" %in% non_defined_arg) args$waa_fun_name <- NA
    if("maa_fun_name" %in% non_defined_arg) args$maa_fun_name <- NA
    if("waa_catch_fun_name" %in% non_defined_arg) args$waa_catch_fun_name <- NA
    check_argument <- names(args) %in% argname
    force <- TRUE
  }

  if(sum(check_argument==FALSE)>0){
    if(force==FALSE){
      stop(paste(names(args)[check_argument==FALSE]), " is not used in func\n")
    }
    else{
      args <- args[check_argument==TRUE]
    }
  }
  return(do.call(func,args,...))
}

#'
#' @export
#' @encoding UTF-8

HCR_default <- function(ssb, Blimit, Bban, beta, year_name){
  beta_gamma <- beta
  tmp <- ssb < Blimit
  beta_gamma[tmp] <- beta[tmp]*(ssb[tmp]-Bban[tmp])/(Blimit[tmp]-Bban[tmp])
  beta_gamma[beta_gamma < 0] <- 0
  return(beta_gamma)
}


#'
#'
#'

if(0){
  update_waa_mat(waa=matrix(c(rep(0,5),10),2,3),
                 naa=matrix(1,2,3),
                 rand=matrix(0,2,3),
                 pars=array(c(0,0,log(1),log(1),2,2),dim=c(2,3),                                                            dimnames=list(age=1:2, pars=c("sd", "b0", "b1"))))
  #   pars
  #age sd b0 b1
  #  1  0  0  2
  #  2  0  0  2
}

update_waa_mat <- update_waa_catch_mat <-function(t,waa,rand,naa,pars_b0,pars_b1){
  waa_tmp <- exp(pars_b0+pars_b1*log(naa[,t,])+rand[,t,])
  replace_tmp <- waa[,t,]==0 & naa[,t,]>0
  waa[,t,][replace_tmp] <- waa_tmp[replace_tmp] # ここでwaa=0のところにだけ数値を入れるので、もともと数値が入っていたら置き換わらない
  waa[,t,]
}

# update_maa_mat <- function(maa,rand,naa,pars_b0,pars_b1,min_value,max_value){
update_maa_mat <- function(t,maa,rand,naa,pars_b0,pars_b1,min_value,max_value){
  maa_org <- maa[,t,]
  maa_pred <- pars_b0+pars_b1*naa[,t,]+rand[,t,]
  maa_pred[maa_pred <= min_value] <- min_value[maa_pred <= min_value]
  maa_pred[maa_pred >= max_value] <- max_value[maa_pred >= max_value]
  is_maa_zero <- apply(maa_org,2,sum)==0 # 全年齢で０が入力されている列＝予測値を入れるべき列の抽出
  maa_org[,is_maa_zero] <- maa_pred[,is_maa_zero] # 上記のところだけ予測値に置き換える
  
  maa_org[naa[,t,]==0] <- 0
  maa[,t,] <- maa_org
}

#' @export
#' @encoding UTF-8

get_wcatch <- function(res){
    if(class(res)%in%"future_new")  return(apply(res$wcaa,c(2,3),sum))
    if(class(res)%in%c("vpa","sam") || "tune" %in% names(res$input)){
        if(!is.null(res$input$dat$waa.catch)) return(colSums(res$input$dat$caa * res$input$dat$waa.catch,na.rm=TRUE))
        if(is.null(res$input$dat$waa.catch)) return(colSums(res$input$dat$caa * res$input$dat$waa,na.rm=TRUE))
    }
}

#' @export
get_ssb <- function(res){
    if(class(res)%in%"future_new")  return(res$SR_mat[,,"ssb"])
    if(class(res)%in%c("vpa","sam") || "tune" %in% names(res$input))  return(colSums(res$ssb, na.rm=TRUE))
}

#' @export
get_U <- function(res){
    if(class(res)%in%"future_new")  return(res$HCR_realized[,,"wcatch"]/apply(res$naa * res$waa_catch,c(2,3),sum))
    if(class(res)%in%c("vpa","sam") || "tune" %in% names(res$input)){
        wcatch <- get_wcatch(res)
        biomass <- colSums(res$naa * res$input$dat$waa,na.rm=TRUE)
        return(wcatch/biomass)
    }
}



#' @export
#' @encoding UTF-8
#'

calc_forward <- function(naa,M,faa,t, plus_age, plus_group = TRUE){
  if(length(dim(naa))==3){
    for(iage in 1:(plus_age-1)) {
      naa[iage+1,t+1,] <- naa[iage,t,]*exp(-M[iage,t,]-faa[iage,t,])
    }
    if(plus_group == TRUE) naa[plus_age,t+1,] <- naa[plus_age,t+1,] + naa[plus_age,t,]*exp(-M[plus_age,t,]-faa[plus_age,t,])
  }
  else{
    for(iage in 1:(plus_age-1)) {
      naa[iage+1,t+1] <- naa[iage,t]*exp(-M[iage,t]-faa[iage,t])
    }
    if(plus_group == TRUE) naa[plus_age,t+1] <- naa[plus_age,t+1] + naa[plus_age,t]*exp(-M[plus_age,t]-faa[plus_age,t])
  }
  return(naa)
}

#' Validate HCR_TAC_preABC (TAC in the year before start_ABC_year) once.
#'
#' The carry-in (TAC - catch in the previous year) is settled in
#' apply_TAC_carryover() only when TAC_reserve_rate in start_ABC_year is not NA,
#' so require it here instead of silently ignoring the carry-in.
#' @noRd
validate_TAC_preABC <- function(HCR_TAC_preABC, HCR_mat, start_ABC_year, future_initial_year, total_nyear, nsim){
  assertthat::assert_that(
    is.list(HCR_TAC_preABC), !is.null(names(HCR_TAC_preABC)),
    all(names(HCR_TAC_preABC) %in% c("TAC", "max_rate")), !is.null(HCR_TAC_preABC$TAC),
    msg = "HCR_TAC_preABC は list(TAC=前年のTAC, max_rate=持ち込みの上限(TACに対する割合)) の形で与えてください（上限なしなら list(TAC=前年のTAC)）。")
  TAC <- HCR_TAC_preABC$TAC; max_rate <- HCR_TAC_preABC$max_rate
  assertthat::assert_that(
    is.numeric(TAC), !anyNA(TAC), all(TAC >= 0),
    length(TAC) %in% c(1, nsim),
    msg = "HCR_TAC_preABC のTACは0以上の数値で、単一の値かnsimの長さのベクトルで与えてください。")
  if(!all(is.na(max_rate))){
    assertthat::assert_that(
      is.numeric(max_rate), !anyNA(max_rate), all(max_rate >= 0),
      length(max_rate) %in% c(1, nsim),
      msg = "HCR_TAC_preABC のmax_rate（持ち込みの上限＝TACに対する割合）は0以上の数値で、単一の値かnsimの長さのベクトルで与えてください（上限なしはNA）。")
  }
  assertthat::assert_that(
    start_ABC_year-1 >= future_initial_year,
    msg = "HCR_TAC_preABC を使う場合、管理開始年(start_ABC_year_name)の前年が将来予測の期間に含まれるようにしてください。")
  assertthat::assert_that(
    !anyNA(HCR_mat[start_ABC_year,,"TAC_reserve_rate"]),
    msg = "HCR_TAC_preABC を使う場合、管理開始年の HCR_TAC_reserve_rate をNA以外にしてください（NAだと持ち込み分が精算されません。使い切るなら0）。")
  invisible(TRUE)
}

#' Validate TAC carryover settings once (called at the start of future_vpa_R).
#'
#' These are static checks over the whole HCR_mat, so they run once up front
#' instead of every projection year inside apply_TAC_carryover.
#' @noRd
validate_TAC_carryover_settings <- function(HCR_mat, do_MSE){
  has_non_na <- function(x) any(!is.na(x))
  ny <- dim(HCR_mat)[1]
  rr <- matrix(HCR_mat[,,"TAC_reserve_rate"],   nrow = ny)   # [year x sim]
  if(!has_non_na(rr)) return(invisible(TRUE))  # 繰越設定なしは検査不要

  # B1: TAC_adjustは真のABC(MSE)が必要。非MSEで設定されているとSR_MSE未定義でクラッシュ。
  assertthat::assert_that(
    isTRUE(do_MSE) || !has_non_na(HCR_mat[,,"TAC_adjust"]),
    msg = "HCR_TAC_adjust は do_MSE=TRUE のときのみ有効です（真のABCの算出にMSEが必要）。do_MSE=TRUE にするか HCR_TAC_adjust=NA にしてください。")

  # B5(part1): rate>1（100%超の取り残し）は漁獲量が負になる無意味な入力
  assertthat::assert_that(
    all(rr <= 1, na.rm = TRUE),
    msg = "TAC_reserve_rate は1以下にしてください（1超は当初ABCの100%超の取り残しで漁獲量が負になります）。")

  # sim間・年間で取り残し(正)/前借り(負)が混在しても、apply_TAC_carryover() が
  # sim単位で方向別に繰越を計算するため、符号の一様性は要求しない。
  invisible(TRUE)
}

#' Apply TAC carryover (banking) / borrowing for one projection year.
#'
#' Behavior-preserving extraction of the carryover block from future_vpa_R
#' (refactor-tac-carryover, phase 2). The body is identical to the original
#' in-loop code; it is only wrapped into a function returning the updated arrays.
#' SR_MSE is referenced only in the borrowing + TAC_adjust branch, so by R's lazy
#' argument evaluation it is never forced in non-MSE runs (preserving the original
#' behavior, including the existing error when non-MSE is combined with TAC_adjust).
#' @noRd
apply_TAC_carryover <- function(HCR_mat, HCR_realized, t, do_MSE, total_nyear,
                                HCR_reserve_denom, HCR_carry_compound, spawner_mat, SR_MSE,
                                N_mat, F_mat, waa_catch_mat, M_mat, Pope, p_pope){
  has_non_na <- function(x) any(!is.na(x))
  # 設定の妥当性検査は validate_TAC_carryover_settings() で future_vpa_R 冒頭に実施済み
  if(has_non_na(HCR_mat[t,,"TAC_reserve_rate"])){
    if(sum(HCR_mat[t,,"expect_wcatch"])==0){
      # non-MSE
      HCR_realized[t,,"original_ABC"] <-
        catch_equation(N_mat[,t,],F_mat[,t,],waa_catch_mat[,t,],M_mat[,t,],Pope=Pope,p.pope=p_pope) %>% colSums()
    }
    else{
      # MSE
      HCR_realized[t,,"original_ABC"] <- HCR_mat[t,,"expect_wcatch"]
    }
    # original_ABC_plus; 貸し借りを精算したあとのABCを計算する
    HCR_realized[t,,"original_ABC_plus"] <- HCR_realized[t,,"original_ABC"] + HCR_realized[t,,"reserved_catch"]
    # 債務超過(前年の繰り入れで精算後ABCが負)のsim。その年は繰り入れ不可とする。
    insolvent <- HCR_realized[t,,"original_ABC_plus"] < 0

    # 実際に漁獲したい量(expect_wcatch)を決める：取り残し率(TAC_reserve_rate)から
    # 各simの方向を判定: 正=取り残し(banking) / 0以下=前借り(borrowing)・設定なし
    banking_sim <- HCR_mat[t,,"TAC_reserve_rate"] > 0
    # 前借り(borrowing)simは資源がBlimitを下回ると前借りしない（reserve_rate=0に倒す）。banking のみの年はスキップ。
    if(!all(banking_sim)){
      if(!do_MSE) below <- (spawner_mat[t,]   < HCR_mat[t,,"Blimit"])
      else        below <- (spawner_mat[t-2,] < HCR_mat[t,,"Blimit"])
      HCR_mat[t, (!banking_sim) & below, "TAC_reserve_rate"]  <- 0
    }

    if(HCR_reserve_denom=="original_ABC_plus"){
      # 増減させたあとのABCをもとにする場合
      HCR_mat[t,,"expect_wcatch"] <- HCR_realized[t,,HCR_reserve_denom] * (1-HCR_mat[t,,"TAC_reserve_rate"])
    }
    if(HCR_reserve_denom=="original_ABC"){
      # もともとのABCをもとにする場合
      HCR_mat[t,,"expect_wcatch"] <- HCR_realized[t,,"original_ABC_plus"] - HCR_realized[t,,"original_ABC"] * HCR_mat[t,,"TAC_reserve_rate"]
    }

    # どの枝で決めたexpect_wcatchも、負なら漁獲不可の下限(0.01)に統一する
    # original_ABC_plusが負（返せない）になってしまっている、または、「繰越」量が想定以上に多すぎる場合
    HCR_mat[t,,"expect_wcatch"] <- pmax(HCR_mat[t,,"expect_wcatch"], 0.01)
    # 債務超過simはその年は繰り入れできず漁獲ゼロ(0.01)とする（TAC_adjust有無に関係なく）
    if(any(insolvent)) HCR_mat[t, insolvent, "expect_wcatch"] <- 0.01

    # 次の年の持ち越し分 (reserved_catch = 基準ABC - expect_wcatch) を計算
    # sim単位で方向別に計算してから選択するので、sim間で取り残し/前借りが混在してもよい
    if(t<total_nyear){
      # 取り残し(banking)simの繰越基準: HCR_carry_compound=TRUE なら繰越込み(original_ABC_plus)を基準に積み上げ、
      # FALSE(既定)はもとのABC(original_ABC)基準で1年限り（もとのABCを超えて繰り越さない）
      banking_base <- if(isTRUE(HCR_carry_compound)) "original_ABC_plus" else "original_ABC"
      carry_bank   <- HCR_realized[t,,banking_base] - HCR_mat[t,,"expect_wcatch"]
      # 前借り(borrowing)simの繰越(=負債)。TAC_adjust使用時は返却量を真のABC(SR_MSE,要do_MSE)で調整
      if(has_non_na(HCR_mat[t,,"TAC_adjust"])){
        carry_borrow <- calc_adjust_TAC(HCR_mat[t,,"expect_wcatch"], HCR_realized[t,,"original_ABC_plus"], SR_MSE[t, ,"real_true_catch"], return_limit=HCR_mat[t,,"TAC_adjust"]) * (-1)
      }
      else{
        carry_borrow <- HCR_realized[t,,"original_ABC_plus"] - HCR_mat[t,,"expect_wcatch"]
      }
      # sim単位で方向別に選択（取り残しsim=carry_bank / 前借り・設定なしsim=carry_borrow）
      ABC_reserve_amount <- ifelse(banking_sim, carry_bank, carry_borrow)
      HCR_realized[t+1,,"reserved_catch"] <- ABC_reserve_amount
      # 債務超過simは返しきれなかった残債を帳消しにする（翌年に繰り越さない）
      if(any(insolvent)) HCR_realized[t+1, insolvent, "reserved_catch"] <- 0
    }
  }
  list(HCR_mat = HCR_mat, HCR_realized = HCR_realized)
}

set_upper_limit_catch <- function(catch_previous_year, catch_current_year, upper_limit){
  upper_catch <- catch_previous_year * upper_limit
  is_over_upper_catch  <- catch_current_year > upper_catch
  catch_current_year[is_over_upper_catch] <- upper_catch[is_over_upper_catch]
  catch_current_year
}

set_lower_limit_catch <- function(catch_previous_year, catch_current_year, lower_limit){
  lower_catch <- catch_previous_year * lower_limit
  is_under_lower_catch  <- catch_current_year < lower_catch
  catch_current_year[is_under_lower_catch] <- lower_catch[is_under_lower_catch]
  catch_current_year
}


#'
#' future_vpaを使ってMSY管理基準値などを計算するwrapper関数
#'
#' @param data_future make_future_dataの返り値
#' @param candidate_PGY PGYの計算候補
#' @param candidate_B0 b0の計算候補
#' @param candidate_Babs Babsの計算候補
#' @param trace.multi （このベクトル）×（管理基準値として計算されるF）の平行状態の資源状態などを計算する。HCR_catchのプロットするときに、この値をもっと細かく設定することが必要になってくるかも
#' @param multi_upper_PGY PGYを計算するときの探索範囲の上限。デフォルトは10だが、うまくいかない場合にはこの数字を少し変えてみるとよいかも。
#'
#' @export
#' @encoding UTF-8
#'

est_MSYRP <- function(data_future, ncore=0, optim_method="R", compile_tmb=FALSE, candidate_PGY=c(0.1,0.6),
                      only_lowerPGY="lower", candidate_B0=-1, candidate_Babs=-1, candidate_Fbase=-1,
                      calc_yieldcurve=TRUE,
                      trace.multi=unique(sort(c(0.001,seq(from=0,to=2,by=0.1),10,100))),
                      select_Btarget=0, select_Blimit=0, select_Bban=0,
                      multi_upper_PGY=10,obj_stat="mean"
                      ){

  res_vpa_MSY <- data_future$input$res_vpa
  res_SR_MSY <-  data_future$input$res_SR
  # F=0からssbがゼロになるまでFを順次大きくしたtraceを実行する
  trace_pre <- frasyr::trace_future(data_future$data, trace.multi=trace.multi, ncore=ncore)
  B0stat <- trace_pre %>% dplyr::filter(fmulti==0) %>% mutate(RP_name="B0")
  trace.multi2 <- unique(range(trace.multi[trace_pre$ssb.mean>0.001]))

  f_range <- range(trace.multi[which.max(trace_pre$catch.mean)+c(-1,1)])
  f_range[f_range==0] <- 0.0001

  # 以降、初期値はそれを参考に決める
  res_future_MSY <- future_vpa(tmb_data = data_future$data,
                               optim_method=optim_method,
                               multi_init=mean(f_range),
                               multi_lower=f_range[1],
                               multi_upper=f_range[2],
                               compile=compile_tmb,
                               obj_stat=obj_stat)

    MSYstat <- res_future_MSY %>% get.stat(use_new_output=TRUE) %>%
      mutate(RP_name="MSY")

      # 他管理基準値を推定するためのオブジェクトを作っておく
    obj_mat <- NULL

    catch_target <- MSYstat[paste0("catch.",obj_stat)] %>% as.numeric()
    ssb_target <- B0stat[paste0("ssb.",obj_stat)] %>% as.numeric() # targetとあるがSB0


    if(candidate_PGY[1]>0){

        obj_mat <- bind_rows(obj_mat,
                             tibble(RP_name    = str_c("PGY",candidate_PGY,"lower",sep="_"),
                                    # obj_value  = candidate_PGY * MSYstat$catch.mean,
                                    obj_value  = candidate_PGY * catch_target,
                                    optim_method=optim_method,
                                    multi_init = res_future_MSY$multi*1.2,
                                    multi_lower= res_future_MSY$multi,
                                    multi_upper= multi_upper_PGY,
                                    objective="PGY"
                                    ))

        if(only_lowerPGY=="both"){
            obj_mat2 <- tibble(RP_name    = str_c("PGY",candidate_PGY,"upper",sep="_"),
                               # obj_value  = candidate_PGY * MSYstat$catch.mean,
                               obj_value  = candidate_PGY * catch_target,
                               optim_method=optim_method,
                               multi_init = res_future_MSY$multi*0.5,
                               multi_upper= res_future_MSY$multi,
                               multi_lower= 0.001,
                               objective="PGY")
            obj_mat <- bind_rows(obj_mat, obj_mat2)
        }
    }

    if(candidate_B0[1]>0){
        ## 0.1という値を決め打ちで与えているため、SBの単位が大きい（SBの値が小さい）資源では
        ## うまく計算できない問題があったので修正
        ## fssb.range <- trace.multi[trace_pre$ssb.mean>0.1]
        fssb.range <- trace.multi[trace_pre$ssb.mean>ssb_target*1e-6]
        obj_mat <- bind_rows(obj_mat,
                             tibble(RP_name    = str_c("B0-",candidate_B0*100,"%"),
                                    # obj_value  = candidate_B0 * B0stat$ssb.mean,
                                    obj_value  = candidate_B0 * ssb_target,
                                    optim_method=optim_method,
                                    multi_init = mean(fssb.range),
                                    multi_upper= max (fssb.range),
                                    multi_lower= 0.001,
                                    objective="SSB"
                                    ))
    }

    if(candidate_Babs[1]>0){
        ## 0.1という値を決め打ちで与えているため、SBの単位が大きい（SBの値が小さい）資源では
        ## うまく計算できない問題があったので修正
        ## fssb.range <- trace.multi[trace_pre$ssb.mean>0.1]        
        fssb.range <- trace.multi[trace_pre$ssb.mean>ssb_target*1e-6]
        obj_mat <- bind_rows(obj_mat,
                             tibble(RP_name    = str_c("Ben-",candidate_Babs,""),
                                    obj_value  = candidate_Babs,
                                    optim_method=optim_method,
                                    multi_init = mean(fssb.range),
                                    multi_upper= max (fssb.range),
                                    multi_lower= 0.001,
                                    objective="SSB"
                                    ))
    }

    if(candidate_Fbase[1]>0){
        obj_mat <- bind_rows(obj_mat,
                             tibble(RP_name    = str_c("Fbase-",round(candidate_Fbase,3),""),
                                    obj_value  = 0,
                                    multi_init = candidate_Fbase,
                                    multi_upper= candidate_Fbase,
                                    multi_lower= candidate_Fbase,
                                    objective="MSY",
                                    optim_method="none"
                                    ))
    }

    # obj_matをまとめてmapで回す
    other_RP_stat <- NULL
    if(!is.null(obj_mat)){

        other_RP_stat <-
            purrr::map_dfr(1:nrow(obj_mat),
                           function(x){
                               res <- future_vpa(tmb_data     = data_future$data,
                                                 optim_method = obj_mat$optim_method[x],
                                                 multi_init   = obj_mat$multi_init[x],
                                                 multi_lower  = obj_mat$multi_lower[x],
                                                 multi_upper  = obj_mat$multi_upper[x],
                                                 compile      = FALSE,
                                                 objective    = obj_mat$objective[x],
                                                 obj_value    = obj_mat$obj_value[x],
                                                 # obj_stat     = "mean"
                                                 obj_stat     = obj_stat
                                                 )
                               # Fの探索範囲の端で解が求まった場合、目標値に到達できていない可能性が高い。
                               # 黙って別の管理基準値と同じ値が入ってしまうことがあるので警告を出す
                               if(obj_mat$optim_method[x]!="none"){
                                 for(i in c("multi_upper","multi_lower")){
                                   if(isTRUE(abs(log(res$multi/obj_mat[[i]][x])) < 1e-3)){
                                     warning(obj_mat$RP_name[x], ": Fの探索範囲の", i, "(",
                                             signif(obj_mat[[i]][x],4),
                                             ")で解が求まりました。目標値(", signif(obj_mat$obj_value[x],4),
                                             ")に到達していない可能性があります。",
                                             "PGYではmulti_upper_PGY、それ以外ではtrace.multiの範囲を確認してください")
                                   }
                                 }
                               }
                               get.stat(res, use_new_output=TRUE)})

        other_RP_stat <- bind_cols(other_RP_stat, select(obj_mat, RP_name))
        print(bind_cols(obj_mat[,1:2], select(other_RP_stat,catch.mean, ssb.mean)))
    }

    all.stat <- bind_rows(MSYstat, B0stat, other_RP_stat)
    sum.stat <- get_summary_stat(all.stat,obj_stat=obj_stat)

    if(calc_yieldcurve==TRUE){
        # update trace
        trace.multi2 <- c(sum.stat$sumvalue$"Fref/Fcur",trace.multi2)
        trace.multi2 <- trace.multi2[trace.multi2>0] %>%
            purrr::map(function(x) x * trace.multi) %>%
            unlist() %>% sort() %>% unique()
        diff.trace <- diff(log(trace.multi2))
        trace.multi2[which(mean(diff.trace)<diff.trace)]
        trace.multi2 <- c(trace.multi2,
                          trace.multi2[which(mean(diff.trace)<diff.trace)] +
                          diff.trace[which(mean(diff.trace)<diff.trace)]/2) %>%
            sort()
        trace_pre2 <- trace_future(data_future$data,
                                   trace.multi=trace.multi2, ncore=ncore)
        trace_pre <- bind_rows(trace_pre,trace_pre2)
        trace_pre <- trace_pre[!duplicated(trace_pre$ssb.mean),]
    }

    res_MSY <- lst(all.stat=all.stat, summary=sum.stat$sumvalue,
                   Fvector=sum.stat$Fvector,input=res_future_MSY$input,
                   input_data=data_future$input,
                   trace=trace_pre, res_vpa=res_vpa_MSY, res_SR=res_SR_MSY)

    res_MSY$summary$perSPR <-
        purrr::map_dbl(1:dim(res_MSY$Fvector)[1],
                   function(x)
                       calc_perspr(fout=res_future_MSY, #format_to_old_future(res_future_MSY),
                                   res_vpa=res_vpa_MSY,Fvector=res_MSY$Fvector[x,]))

    # define RP.definition for Btarget
    if(select_Btarget!=0){
        if(select_Btarget<0){
            print(select(res_MSY$summary,-Catch.CV))
            select_Btarget <- readline("Enter row number to be Btarget: ")
            select_Btarget <- as.integer(select_Btarget)
        }
        res_MSY$summary$RP.definition[1] <- NA
        res_MSY$summary$RP.definition[select_Btarget] <- "Btarget0"
    }
    # define RP.definition for Blimit
    if(select_Blimit!=0){
        if(select_Blimit<0){
            print(select(res_MSY$summary,-Catch.CV))
            select_Blimit <- readline("Enter row number to be Blimit: ")
            select_Blimit <- as.integer(select_Blimit)
        }
        res_MSY$summary$RP.definition[which(res_MSY$summary$RP.definition=="Blimit0")] <- NA
        res_MSY$summary$RP.definition[select_Blimit] <- "Blimit0"

    }
    # define RP.definition for Bban
    if(select_Bban!=0){
        if(select_Bban<0){
            print(select(res_MSY$summary,-Catch.CV,-RP.definition))
            select_Bban <- readline("Enter row number to be Bban: ")
            select_Bban <- as.integer(select_Bban)
        }
        res_MSY$summary$RP.definition[which(res_MSY$summary$RP.definition=="Bban0")] <- NA
        res_MSY$summary$RP.definition[select_Bban] <- "Bban0"
    }

  res_MSY$res_future_MSY <- res_future_MSY
  res_MSY$data_future_MSY <- data_future
  return(res_MSY)

}

#' @export
#'

est_MSYRP_proxy <- function(data_future,
                            Fmsy_proxy_candidate=c("Fmax","F0.1","F%spr"),
                            msy_SPR_candidate=c(30,40),
                            Blimit_candidate=c("Bmin","10%B0","Babs"),
                            Babs_value = 1000,
                            Bban_candidate=c("0","0.1Blimit","0.2Blimit"), # not calculate all statistics
                            select_Btarget="F%spr30",
                            select_Blimit="Bmin",
                            select_Bban="0",
                            F.range = seq(from=0,to=2,length=101),
                            obj_stat = "mean"
                            ){

  # waa_fun, maa_fun=TRUEの場合にはFbaseの管理基準値は計算できない
  assertthat::assert_that(data_future$input$waa_fun==FALSE)
  assertthat::assert_that(data_future$input$maa_fun==FALSE)
  assertthat::assert_that(data_future$input$waa_catch_fun==FALSE)

  # candidateとして受け付けるもの以外ははねる
  assertthat::assert_that(all(Fmsy_proxy_candidate %in% c("Fmax","F0.1","F%spr")))
  assertthat::assert_that(all(Blimit_candidate     %in% c("Bmin","10%B0","Babs")))
  assertthat::assert_that(all(Bban_candidate       %in% c("0","0.1Blimit","0.2Blimit")))

  Babs_vector <- numeric()
  if("Bmin" %in% Blimit_candidate) Babs_vector <- c(Babs_vector, "Bmin" = min(colSums(data_future$input$res_vpa$ssb, na.rm=TRUE)))
  if("Babs" %in% Blimit_candidate){
    names(Babs_value) <- str_c("Babs",1:length(Babs_value))
    Babs_vector <- c(Babs_vector, Babs_value)
  }
  if("10%B0" %in% Blimit_candidate){
    candidate_B0 <- c("10%B0"=0.1)
  }
  else{
    candidate_B0 <- -1
  }

  lastyear <- dim(data_future$data$waa_mat[,,1])[[2]]
  waa <- data_future$data$waa_mat[,lastyear,1]
  tmp <- waa!=0
  waa <- waa[tmp]
  maa <- data_future$data$maa_mat[tmp,lastyear,1]
  M   <- data_future$data$M_mat  [tmp,lastyear,1]
  waa.catch <- data_future$data$waa_catch_mat[tmp,lastyear,1]
  futureF <- data_future$data$faa_mat[tmp,lastyear,1]

  # Fmsy proxyを計算
  age_name <- as.numeric(rownames(data_future$input$res_vpa$naa))
  age_name <- age_name[tmp]

  res_refF <- ref.F(res      = NULL,
                    Fcurrent = futureF,
                    waa      = waa,
                    maa      = maa,
                    M        = M,
                    waa.catch  = waa.catch,
                    rps.vector = NULL,
                    Pope     = data_future$input$Pope,
                    p.pope   = data_future$input$p.pope,
                    min.age  = min(age_name),
                    max.age  = ifelse(data_future$input$res_vpa$input$plus.group==FALSE, max(age_name), Inf),
                    pSPR     = msy_SPR_candidate,plot=FALSE,
                    F.range = F.range)

  f_proxy_vector <- numeric()

  if("Fmax" %in% Fmsy_proxy_candidate) f_proxy_vector <- c(f_proxy_vector, Fmax=res_refF$summary$Fmax[3])
  if("F0.1" %in% Fmsy_proxy_candidate) f_proxy_vector <- c(f_proxy_vector, F0.1=res_refF$summary$F0.1[3])
  if("F%spr" %in% Fmsy_proxy_candidate){
    if(length(msy_SPR_candidate)>1) label <- str_c("FpSPR.",msy_SPR_candidate,".SPR")
    if(length(msy_SPR_candidate)==1) label <- str_c("X",msy_SPR_candidate,".SPR")
    tmp <- res_refF$summary[3,label]
    names(tmp) <- str_c("F%spr", msy_SPR_candidate)
    f_proxy_vector <- c(f_proxy_vector, tmp)
  }

  f_proxy_vector <- f_proxy_vector %>% unlist()

  #一気にest_MSYRPで計算
  res_MSY <- est_MSYRP(data_future=data_future, ncore=0, optim_method="R",
                       candidate_PGY=-1,
                       candidate_Babs=Babs_vector, candidate_B0=candidate_B0,
                       candidate_Fbase=f_proxy_vector,
                       calc_yieldcurve=FALSE,
                       obj_stat=obj_stat)

  allRP <- c(candidate_B0, Babs_vector,f_proxy_vector)
  allRP <- allRP[allRP>0]

  # dynamic Bmsyを計算
  # res_MSY$dynamic_Bmsy <- calc_dmsy()
  res_MSY$summary$RP_name[-1:-2] <- names(allRP)

  # selct reference points
  assertthat::assert_that(select_Btarget %in% res_MSY$summary$RP_name)
  assertthat::assert_that(select_Blimit  %in% res_MSY$summary$RP_name)

  res_MSY$summary$RP.definition[] <- NA
  res_MSY$summary$RP.definition[res_MSY$summary$RP_name==select_Btarget] <- "Btarget0"
  res_MSY$summary$RP.definition[res_MSY$summary$RP_name==select_Blimit]  <- "Blimit0"

  Blimit <- derive_RP_value(res_MSY$summary, "Blimit0")$SSB
  # Bbanは数値のみ入れる
  for(i in 1:length(Bban_candidate)){
    bban_summary <- tibble(RP_name = Bban_candidate[i],
                           SSB     = case_when(
                             Bban_candidate[i]=="0.1Blimit" ~ 0.1*Blimit,
                             Bban_candidate[i]=="0.2Blimit" ~ 0.2*Blimit,
                             Bban_candidate[i]=="0"          ~ 0)) %>%
      mutate(SSB2SSB0=SSB/res_MSY$summary$SSB[2])
    res_MSY$summary <-bind_rows(res_MSY$summary,bban_summary)
  }
  assertthat::assert_that(select_Bban    %in% res_MSY$summary$RP_name)
  res_MSY$summary$RP.definition[res_MSY$summary$RP_name==select_Bban]    <- "Bban0"

  res_MSY$res_refF <- res_refF

  return(res_MSY)
}


calc_adjust_TAC <- function(Ct, ABCorg, ABCtrue, return_limit=1){
  #zero_vector <- rep(0,length(Ct))
  return_amount <- Ct-ABCtrue
  return_amount[return_amount<0] <- 0 # 負になったケースは返さなくて良い（でも，使わなかった分をもらえるわけではない）
  upper_limit_return <- return_limit * (Ct - ABCorg) # 返す量の上限 return_amount <- Infにすると上限なし
  return_amount[upper_limit_return < return_amount] <- upper_limit_return[upper_limit_return<return_amount]

  return_amount
}

#' ブートストラップ等でmake_future_dataをリスト化したものからfuture_vpaにインプットとして入れる将来予測のデータを生成する関数
#'
#' @param data_future_list 各要素にmake_future_dataのオブジェクトが格納されているリスト
#' @export
#' @encoding UTF-8

unlist_future_data = function(data_future_list) {
  all_names = names(data_future_list[[1]]$data)
  mat_names = all_names[str_detect(all_names,"_mat")]
  other_names = all_names[!(str_detect(all_names,"_mat"))]
  return = list()
  for(i in 1:length(other_names)) return$data[[other_names[i]]] <- data_future_list[[1]]$data[[other_names[i]]]
  for(j in 1:length(data_future_list)) {
    for(i in 1:length(mat_names)) {
      if(mat_names[i] %in% c("SR_mat","HCR_mat")) {
        return$data[[mat_names[i]]] <- abind::abind(return$data[[mat_names[i]]],data_future_list[[j]]$data[[mat_names[i]]],along=2)
      } else {
        return$data[[mat_names[i]]] <- abind::abind(return$data[[mat_names[i]]],data_future_list[[j]]$data[[mat_names[i]]],along=3)
      }
    }
    return$input[[j]] <- data_future_list[[j]]$input
  }

  return$data$nsim <- return$input$nsim <- dim(return$data$caa_mat)[3]

  # rename matrix name
  for(i in 1:length(mat_names)){
      if(mat_names[i] %in% c("SR_mat","HCR_mat")) {
          dimnames(return$data[[mat_names[i]]])[[2]] <- 1:return$data$nsim
      }
      else{
          dimnames(return$data[[mat_names[i]]])[[3]] <- 1:return$data$nsim
      }
  }

  return$input <- return$input[[1]] #est_MSYRPでinput$plus_group（など？）を利用するので一つ目を入れておく（これでいい？）
  return$input$nsim <- dim(return$data$caa_mat)[3]
  return( return )
}

