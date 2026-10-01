// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
// [[Rcpp::export]]
Rcpp::List ccw_logit(const Eigen::Map<Eigen::MatrixXd> X,
                    const Eigen::Map<Eigen::VectorXd> y,
                    const Eigen::Map<Eigen::VectorXd> freq,
                    Eigen::VectorXd beta, int maxit=50) {
  int n=X.rows(), p=X.cols();
  Eigen::VectorXd eta(n),prob(n),w(n),score(p),delta(p);
  Eigen::MatrixXd info(p,p);
  bool converged=false; int iteration=0;
  auto evaluate=[&](const Eigen::VectorXd &b) {
    Eigen::VectorXd e=X*b; double ll=0;
    for(int i=0;i<n;i++) ll+=freq[i]*(y[i]*e[i]-(std::max(e[i],0.0)+std::log1p(std::exp(-std::abs(e[i])))));
    return ll;
  };
  double ll=evaluate(beta);
  for(iteration=0;iteration<maxit;iteration++) {
    eta.noalias()=X*beta;
    for(int i=0;i<n;i++) {
      prob[i]=1.0/(1.0+std::exp(-eta[i]));
      w[i]=freq[i]*std::max(prob[i]*(1-prob[i]),1e-15);
    }
    score.noalias()=X.transpose()*(freq.array()*(y-prob).array()).matrix();
    info.noalias()=X.transpose()*(X.array().colwise()*w.array()).matrix();
    Eigen::LDLT<Eigen::MatrixXd> solver(info);
    if(solver.info()!=Eigen::Success) Rcpp::stop("Information matrix factorization failed");
    delta=solver.solve(score);
    double step=1.0, candidate=evaluate(beta+delta);
    while(candidate<ll-1e-8 && step>1e-8) {
      step*=.5; candidate=evaluate(beta+step*delta);
    }
    beta+=step*delta;
    double change=std::abs(candidate-ll)/(1+std::abs(ll)); ll=candidate;
    if(change<1e-10 && (step*delta).cwiseAbs().maxCoeff()<1e-6) {converged=true;break;}
  }
  eta.noalias()=X*beta;
  for(int i=0;i<n;i++) prob[i]=1.0/(1.0+std::exp(-eta[i]));
  return Rcpp::List::create(Rcpp::Named("coefficients")=beta,Rcpp::Named("fitted.values")=prob,
    Rcpp::Named("converged")=converged,Rcpp::Named("iterations")=iteration+1);
}
