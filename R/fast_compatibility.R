# Vectorized implementation of the frozen compatibility algorithm.
# All columns and row ordering are checked against the original function.
create_grace_clones_reference <- create_grace_clones
create_grace_clones <- function(dt,G=4L) {
  base<-rbindlist(list(copy(dt)[,analysis_strategy:=0L],
                       copy(dt)[,analysis_strategy:=1L]))
  base[,clone_id:=paste(id,analysis_strategy,sep='_')]
  setorder(base,clone_id,t)
  group<-rleid(base$clone_id)
  before<-which(!duplicated(group))-1L
  within_cumsum<-function(x) {
    total<-cumsum(x)
    total-c(0L,total)[before+1L][group]
  }
  base[,required_by_now:=within_cumsum(required_start_now)>0]
  base[,compatible_start:=start_now==1 & observed_new_drug==analysis_strategy]
  base[,wrong_start:=start_now==1 & observed_new_drug!=analysis_strategy]
  base[,compatible_start_int:=as.integer(compatible_start)]
  base[,started_before:=(within_cumsum(compatible_start_int)-compatible_start_int)>0]
  base[,ever_compatible_started:=started_before|compatible_start]
  base[,deviation:=0L]
  base[wrong_start==TRUE,deviation:=1L]
  base[required_start_now==1 & !started_before & !compatible_start,deviation:=1L]
  base[started_before==TRUE & observed_action%in%c('switch','stop'),deviation:=1L]
  base[t>G & !ever_compatible_started,deviation:=1L]
  base[,censored_prev:=within_cumsum(deviation)-deviation]
  base<-base[censored_prev==0]
  base[,outcome_eligible:=deviation==0]
  base[,implementation:='cloned_censoring_ipw']
  base[]
}
