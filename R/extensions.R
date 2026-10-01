# Additional mechanisms fixed before examination of their performance.
# Standard recovers the submitted grace DGM with exactly the same RNG order.
simulate_extension <- function(n,K=20L,G=4L,gamma=.8,seed=1L,
                               scenario=c('standard','severe_support','complex')) {
  scenario<-match.arg(scenario); set.seed(seed)
  id<-seq_len(n); x1<-rnorm(n);x2<-rbinom(n,1,.45);x3<-rnorm(n)
  l0<-.6*x1+.5*x2+rnorm(n); L<-l0;a<-rep(0L,n)
  alive<-rep(TRUE,n);started<-rep(FALSE,n);drug<-rep(NA_integer_,n)
  rows<-vector('list',K)
  for(tt in seq_len(K)) {
    L<-.65*L+.25*a+.25*x1+.20*x2+
       if(scenario=='complex') .10*sin(L)+.15*x1*x2 else 0
    L<-L+rnorm(n,0,.8)
    required<-as.integer(tt<=G & (L>.50|tt==G))
    p_lp<--1.35+.45*L+.15*x3+.08*tt
    q_lp<--.05+.30*x1+.15*x2+.15*L
    if(scenario=='complex') {
      p_lp<-p_lp+.20*sin(L)+.20*x1*x2
      q_lp<--.05+.75*x1+.40*x2+.35*L+.25*x1*L
    }
    if(scenario=='severe_support')p_lp<-p_lp-1.25*required
    start<-rbinom(n,1,plogis(p_lp))*as.integer(alive & !started & tt<=G)
    newdrug<-rbinom(n,1,plogis(q_lp))
    a<-ifelse(start==1,newdrug,a);drug<-ifelse(start==1,newdrug,drug)
    started<-started|(start==1)
    sw_lp<--4+gamma*L+.20*x3+.15*tt/K
    stop_lp<--4.25+.25*L+.15*x2
    if(scenario=='complex') {sw_lp<-sw_lp+.25*sin(L)+.20*x1*L;stop_lp<-stop_lp+.15*x2*L}
    if(scenario=='severe_support') {sw_lp<-sw_lp+1;stop_lp<-stop_lp+1}
    sw<-rbinom(n,1,plogis(sw_lp))*as.integer(alive & started & start==0)
    disc<-rbinom(n,1,plogis(stop_lp))*as.integer(alive & started & start==0)
    action<-fifelse(start==1,'start',fifelse(sw==1,'switch',fifelse(disc==1,'stop','none')))
    a<-ifelse(sw==1,1-a,a);a<-ifelse(disc==1,0L,a)
    y_lp<--4.35+.035*tt+log(.8)*a+.75*L+.25*x1+.35*x2
    if(scenario=='complex')y_lp<-y_lp+.20*x1*a+.15*L^2/(1+abs(L))
    y<-rbinom(n,1,plogis(y_lp))*as.integer(alive)
    rows[[tt]]<-data.table(id=id,t=tt,family='grace',grace_regime='stable',
      x1=x1,x2=x2,x3=x3,l0=l0,l_t=L,current_a=a,ever_started=as.integer(started),
      started_drug=drug,start_now=as.integer(start),observed_new_drug=newdrug,
      observed_action=action,required_start_now=required,event=y,at_risk=as.integer(alive),
      extension=scenario,true_p_start=plogis(p_lp),true_q1=plogis(q_lp),
      true_p_switch=plogis(sw_lp),true_p_stop=plogis(stop_lp))
    alive<-alive & y==0
  }
  out<-rbindlist(rows)[at_risk==1];setkey(out,id,t);out
}

extension_oracle <- function(d) {
  qg<-ifelse(d$analysis_strategy==1,d$true_q1,1-d$true_q1)
  p<-d$true_p_start;sw<-d$true_p_switch;disc<-d$true_p_stop
  ifelse(d$started_before,sw+disc-sw*disc,
    ifelse(d$required_start_now==1,1-p*qg,p*(1-qg)))
}

run_extension <- function(scenario,G,replicate,n=50000L) {
  seed<-40260923L+100000L*match(scenario,c('standard','severe_support','complex'))+1000L*G+replicate
  observed<-simulate_extension(n,G=G,scenario=scenario,seed=seed)
  d<-add_phase(create_grace_clones(observed,G))
  ans<-list();clips<-list();risksets<-list();j<-0L
  for(spec in c('rich_aligned','phase_specific','oracle','omit_ltv')) {
    # A deterministic numerator cancels within every arm-time hazard and its
    # influence function. Its bounded value is (1-bound), so overall oracle
    # weight magnitudes/row ESS are not compared with stabilized fitted models.
    if(spec=='oracle')pr<-list(den=extension_oracle(d),num=rep(0,nrow(d)))
    else pr<-fit_probabilities(d,spec,.8)
    clips[[spec]]<-d[,.(n=.N,den_clipped=sum(pr$den[.I]<.001|pr$den[.I]>.999),
      num_clipped=sum(pr$num[.I]<.001|pr$num[.I]>.999)),by=.(analysis_strategy,phase,t)]
    clips[[spec]][,model_spec:=spec]
    # Use the same fitted probabilities for all bounding sensitivities.
    for(bound in c(.001,0,.005)) {
      z<-weighted_rows(d,pr,bound);res<-fast_risk(z)
      res[,`:=`(model_spec=spec,bound=bound)];j<-j+1L;ans[[j]]<-res
      if(bound==.001) {
        risksets[[spec]]<-z[,.(n_risk=uniqueN(id),ess=kish_ess(weight),
          relative_ess=kish_ess(weight)/.N,max_weight=max(weight)),by=.(analysis_strategy,t)]
        risksets[[spec]][,model_spec:=spec]
      }
    }
  }
  decorate<-function(x){x[,`:=`(extension=scenario,G=G,replicate=replicate,n=n,seed=seed)];x}
  list(estimates=decorate(rbindlist(ans)),clipping=decorate(rbindlist(clips)),
       risksets=decorate(rbindlist(risksets)))
}
