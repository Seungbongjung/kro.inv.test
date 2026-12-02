#' Test statistic based on the largest eigenvalue of the sample core under the null
#'
#' Implement the Monte-Carlo simulations of the test statistic based on the largest eigenvalue of the sample core \eqn{\hat{C}} for Gaussian populations as benchmark cases under the null hypothesis of separability.
#' Here the sample core \eqn{\hat{C}} refers to the core component of the sample covariance matrix \eqn{S}.
#' The test statistic may be transformed to approximate the Tracy-Widom (\code{TW}) law if \code{trans=TRUE}. This transformation is based on the quantities depending only on \eqn{(n,p_1,p_2)} (see Conjecture 1 of Sung and Hoff (2025)).
#' Unless transformed, the function will return the values of \eqn{\lambda_1 (\hat{C})}.
#' Also, if the mean is assumed to be known, you may not center the data (\code{center=FALSE}). Otherwise, the data should be centered (\code{center=TRUE}).
#'
#' @param n the sample size.
#' @param p1 the row dimension.
#' @param p2 the column dimension.
#' @param center logical, whether to center the data or not; TRUE by default.
#' @param trans logical,whether to transform the test statistic to approximate \code{TW}-law or not; FALSE by default.
#' @param samp.num the number of iterations for the Monte-Carlo simulation; 1000 by default.
#' @param iter the unit number at which to print the number of current iterations; 10 by default.
#'
#' @return the vector of \code{samp.num} Monte-Carlo simulated test statistics based on the largest eigenvalue of the sample core.
#'
#' @author Bongjung Sung
#'
#' @examples
#' p1=10; p2=10; n=400
#' set.seed(100)
#' large.eig.null(n,p1,p2,center=FALSE,samp.num=20)
#'
#' @references
#' Sung, B. and Hoff, P. (2025). Testing Separability of High-Dimensional Covariance Matrices.
#' arXiv preprint arXiv:2506.17463.
#'
#' @import RSpectra
#' @import covKCD
#' @export
large.eig.null=function(n,p1,p2,center=TRUE,trans=FALSE,samp.num=1000,iter=10){

  p=p1*p2

  test.stat=NULL

  for(i in 1:samp.num){

    # generate the data under the null
    # assuming Sigma=I_p by virtue of the Kronecker-invariance.
    X=matrix(rnorm(n*p),ncol=p)
    if(center==TRUE){
      X=scale(X,center=center,scale=FALSE)
    }

    S=crossprod(X,X)/n
    S.kcd=covKCD::covKCD(S,p1,p2)

    if(n>=p){
      null.stat=RSpectra::eigs_sym(S.kcd$C,1)$values
    }else{
      K1.inv.root=sym.inv.root(S.kcd$K1)
      K2.inv.root=sym.inv.root(S.kcd$K2)
      X.whit=tcrossprod(X,kronecker(K2.inv.root,K1.inv.root))
      null.stat=(RSpectra::svds(X.whit,1)$d)^2/n
    }

    if(trans==TRUE){
        y=p/n
        E.plus=(1+sqrt(y))^2
        gamma0=(sqrt(y)/(1+sqrt(y))^4)^(1/3)
        null.stat=gamma0*n^(2/3)*(null.stat-E.plus)
    }
    test.stat=c(test.stat,null.stat)


    if(i%%iter==0){
      message(i,"th iteration done.",sep="")
    }

  }

  return(test.stat)

}


#' Test statistic based on the largest eigenvalue of the sample core under the alternative regime
#'
#' Implement the Monte-Carlo simulations of the test statistic based on the largest eigenvalue of the sample core \eqn{\hat{C}} for Gaussian populations as benchmark cases under the alternative regime.
#' Here the sample core \eqn{\hat{C}} refers to the core component of the sample covariance matrix \eqn{S}.
#' The test statistic may be transformed to approximate the Tracy-Widom (\code{TW}) law if \code{trans=TRUE}, particularly under the local alternative regime (see Appendix C.2 of Sung and Hoff (2025)). This transformation is based on the quantities depending only on \eqn{(n,p_1,p_2)} (see Conjecture 1 of Sung and Hoff (2025)).
#' Unless transformed, the function will return the values of \eqn{\lambda_1 (\hat{C})}.
#' Also, if the mean is assumed to be known, you may not center the data (\code{center=FALSE}). Otherwise, the data should be centered (\code{center=TRUE}).
#'
#' @param n the sample size.
#' @param p1 the row dimension.
#' @param p2 the column dimension.
#' @param sigma the population covariance matrix.
#' @param center logical, whether to center the data or not; TRUE by default.
#' @param trans logical,whether to transform the test statistic to approximate \code{TW}-law or not; FALSE by default.
#' @param samp.num the number of iterations for the Monte-Carlo simulation; 1000 by default.
#' @param iter the unit number at which to print the number of current iterations; 10 by default.
#'
#' @return the vector of \code{samp.num} Monte-Carlo simulated test statistics based on the largest eigenvalue of the sample core under \eqn{N_{p_1 \times p_2}(0, \code{sigma})}.
#'
#' @author Bongjung Sung
#'
#' @examples
#' p1=12; p2=8; n=120
#'
#' set.seed(100)
#' para.list=pi.rank2.core(p1,p2,lambda.gen=FALSE)
#'
#' lambda=1-(1/(96/2+1))
#' Sigma=pi.core(para.list,lambda0=lambda)
#' large.eig.alt(n,p1,p2,sigma=Sigma,center=FALSE,samp.num=20)
#'
#' @references
#' Sung, B. and Hoff, P. (2025). Testing Separability of High-Dimensional Covariance Matrices.
#' arXiv preprint arXiv:2506.17463.
#'
#' @import RSpectra
#' @import covKCD
#' @export
large.eig.alt=function(n,p1,p2,sigma,center=TRUE,trans=FALSE,samp.num=1000,iter=10){

  p=p1*p2

  if(ncol(sigma)!=p){
    stop("Incorrectly specified covariance matrix: the dimension should match with the data.")
  }

  # symmetric root of covariance matrix
  sigma.root=sym.root(sigma)

  test.stat=NULL

  for(i in 1:samp.num){

    X=tcrossprod(matrix(rnorm(n*p),ncol=p),sigma.root)
    if(center==TRUE){
      X=scale(X,center=center,scale=FALSE)
    }

    S=crossprod(X,X)/n
    S.kcd=covKCD::covKCD(S,p1,p2)

    if(n>=p){
      alt.stat=RSpectra::eigs_sym(S.kcd$C,1)$values
    }else{
      K1.inv.root=sym.inv.root(S.kcd$K1)
      K2.inv.root=sym.inv.root(S.kcd$K2)
      X.whit=tcrossprod(X,kronecker(K2.inv.root,K1.inv.root))
      alt.stat=(RSpectra::svds(X.whit,1)$d)^2/n
    }

    if(trans==TRUE){
      y=p/n
      E.plus=(1+sqrt(y))^2
      gamma0=(sqrt(y)/(1+sqrt(y))^4)^(1/3)
      alt.stat=gamma0*n^(2/3)*(alt.stat-E.plus)
    }
    test.stat=c(test.stat,alt.stat)


    if(i%%iter==0){
      message(i,"th iteration done.",sep="")
    }

  }

  return(test.stat)

}


#' Empirical power of the test based on the largest eigenvalue of the sample core under Gaussian populations
#'
#' Evaluate the empirical power of the test based on \eqn{\lambda_1 (\hat{C})} with \eqn{n} i.i.d. random matrices generated according to \eqn{N_{p_1 \times p_2} (0, \Sigma)} for the sample core \eqn{\hat{C}} with given \eqn{\Sigma} (specified in \code{sigma}).
#' The power is evaluated with the transformed \eqn{\lambda_1 (\hat{C})} so that it may follow the Tracy-Widom law under the null and some local alternative regimes (see Section 5.2 and Appendix C.1--C.2 of Sung and Hoff (2025)).
#' Given a level \eqn{\alpha \in (0,1)} (specified in \code{alpha}), both parametric and nonparametric power are evaluated. For the parametric power, the p-value (\code{para.pval}) is first evaluated for each test statistic by comparing it to the Monte-Carlo approximated null distribution (\code{null.stat}).
#' However, since the justification of the Tracy-widom law is not theoretically addressed, we do not RECOMMEND to use the nonparametric power to compare it with other separability tests.
#' Then the power (\code{para.power}) is evaluated as the proportion of these p-values smaller than \eqn{\alpha}. Similarly, to compute the nonparametric power, the p-value (\code{nonpara.pval}) is first evaluated for each test statistic by comparing it to the Tracy-Widom law.
#' Finally, the power (\code{nonpara.power}) is evaluated as an analogy to \code{para.power}. For details, see Section 5.3 of Sung and Hoff (2025).
#' If the mean is assumed to be known, you may not center the data (\code{center=FALSE}). Otherwise, you should center the data (\code{center=TRUE}).
#'
#' @param n the sample size.
#' @param p1 the row dimension.
#' @param p2 the column dimension.
#' @param sigma the population covariance matrix.
#' @param alpha the level of the test.
#' @param center logical, whether to center the data or not; TRUE by default.
#' @param null.samp.num the number of iterations for the Monte-Carlo simulation of the test statistics under the null; 1000 by default.
#' @param alt.samp.num the number of iterations for the Monte-Carlo simulation of the test statistics under the alternative; 1000 by default.
#' @param iter the unit number at which to print the number of current iterations; 10 by default.
#'
#' @return \code{large.eig.power} returns a list of the following elements:
#' \describe{
#' \item{alt.stat}{the vector of \code{alt.samp.num} Monte-Carlo simulated test statistics under \eqn{N_{p_1 \times p_2}(0, \code{sigma})} after some transformation;}
#' \item{null.stat}{the vector of \code{null.samp.num} Monte-Carlo simulated test statistics under the null after some transformation;}
#' \item{para.pval}{the vector of p-values for each test statistic in \code{alt.stat} evaluated based on Monte-Carlo approximated empirical null distribution (\code{null.stat});}
#' \item{para.power}{the proportion of the p-values in \code{para.pval} smaller than \code{alpha};}
#' \item{nonpara.pval}{the vector of p-values for each test statistic in evaluated by comparing the test statistic to the Tracy-Widom law;}
#' \item{nonpara.power}{the proportion of the p-values in \code{nonpara.pval} smaller than \code{alpha}.}
#' }
#'
#' @author Bongjung Sung
#'
#' @examples
#' p1=10; p2=12; n=200
#'
#' set.seed(100)
#' para.list=pi.rank2.core(p1,p2,lambda.gen=FALSE)
#'
#' lambda=1-(0.84/(120/2+0.84))
#' Sigma=pi.core(para.list,lambda0=lambda)
#' large.eig.power(n,p1,p2,Sigma,center=FALSE,null.samp.num=20,alt.samp.num=20)
#'
#' @references
#' Sung, B. and Hoff, P. (2025). Testing Separability of High-Dimensional Covariance Matrices.
#' arXiv preprint arXiv:2506.17463.
#'
#' @import RMTstat
#' @export
large.eig.power=function(n,p1,p2,sigma,alpha=0.05,center=TRUE,null.samp.num=1000,alt.samp.num=1000,iter=10){

  message("Simulating the test statistics under the alternative.")
  alt.stat=large.eig.alt(n,p1,p2,sigma,center=center,trans=TRUE,samp.num=alt.samp.num,iter=iter)

  message("Simulating the test statistics under the null.")
  null.stat=large.eig.null(n,p1,p2,center=FALSE,trans=TRUE,samp.num=null.samp.num,iter=iter)

  # computing p-values
  para.pval=apply(matrix(alt.stat,ncol=alt.samp.num),2,FUN=function(x){mean(x<null.stat)})
  nonpara.pval=1-RMTstat::ptw(alt.stat,beta=1)

  # computing power
  para.power=mean(para.pval<alpha)
  nonpara.power=mean(nonpara.pval<alpha)

  return(list(alt.stat=alt.stat,null.stat=null.stat,para.pval=para.pval,nonpara.pval=nonpara.pval,
              para.power=para.power,nonpara.power=nonpara.power))

}


#' Empirical power of the test based on the largest eigenvalue of the sample core with the given data
#'
#' Evaluate the empirical power of the test based on \eqn{\lambda_1 (\hat{C})} with the tensor data, \eqn{Y \in \mathbb{R}^{n \times p_1 \times p_2}}.
#' The power is evaluated with the transformed \eqn{\lambda_1 (\hat{C})} so that it may follow the Tracy-Widom law under the null and some local alternative regimes (see Section 5.2 and Appendix C.1--C.2 of Sung and Hoff (2025)).
#' The parametric p-value (\code{para.pval}) is evaluated for each test statistic by comparing it to the Monte-Carlo approximated null distribution (\code{null.stat}).
#' On the other hand, the nonparametric p-value (\code{nonpara.pval}) is evaluated for each test statistic by comparing it to the Tracy-Widom law.
#' #' However, since the justification of the Tracy-widom law is not theoretically addressed, we do not RECOMMEND using the nonparametric power to compare it with other separability tests.
#' For details, see Section 5.3 of Sung and Hoff (2025). If the mean is assumed to be known, you may not center the data (\code{center=FALSE}). Otherwise, you should center the data (\code{center=TRUE}).
#'
#' @param dat the \eqn{n \times p1 \times p2} data tensor (sample x row x column).
#' @param center logical, whether to center the data or not; TRUE by default.
#' @param samp.num  the number of iterations for simulating the transformed null test statistic; 1000 by default.
#' @param iter the unit number at which to print the number of current iterations; 10 by default.
#'
#' @return \code{large.eig.power.dat} returns a list with the following elements:
#' \describe{
#' \item{test.stat}{the computed test statistic based on \code{dat} after some transformation;}
#' \item{null.stat}{the vector of \code{samp.num} Monte-Carlo simulated null test statistics after some transformation;}
#' \item{para.pval}{the p-value evaluated based on Monte-Carlo approximated empirical null distribution (\code{null.stat});}
#' \item{nonpara.pval}{the p-value evaluated by comparing the test statistic to the Tracy-Widom law.}
#' }
#'
#' @author Bongjung Sung
#'
#' @examples
#' p1=10; p2=12; r=4; n=150
#' p=p1*p2
#'
#' set.seed(100)
#' para.list=pi.rank_r.core(p1,p2,r,lambda.gen=FALSE)
#'
#' # local alternative
#' Sigma=pi.core(para.list,lambda0=0.8)
#' Sigma.root=sym.root(Sigma)
#' dat=crossprod(Sigma.root,matrix(rnorm(n*p),ncol=n))
#' dat=array(dat,dim=c(p1,p2,n))
#' dat=aperm(dat,perm=c(3,1,2))
#' large.eig.power.dat(dat,center=FALSE,samp.num=20)
#'
#' @references
#' Sung, B. and Hoff, P. (2025). Testing Separability of High-Dimensional Covariance Matrices.
#' arXiv preprint arXiv:2506.17463.
#'
#' @import RSpectra
#' @import covKCD
#' @import RMTstat
#' @export
large.eig.power.dat=function(dat,center=TRUE,samp.num=1000,iter=10){

  # dimension of data
  dat.dim=dim(dat)
  n=dat.dim[1]; p1=dat.dim[2]; p2=dat.dim[3]; p=p1*p2

  # computing the test statistic

  if(n>=p){
    S=dat2cov(dat,center=center)
    S.core=covKCD::covKCD(S,p1,p2)$C
    test.stat=RSpectra::eigs_sym(S.core,1)$values
  }else{
    dat=aperm(dat,perm=c(2,3,1))
    X=matrix(dat,ncol=n)
    X=t(X)
    X=scale(X,center=center,scale=FALSE)
    S.kcd=covKCD::covKCD(crossprod(X,X)/n,p1,p2)
    K1.inv.root=sym.inv.root(S.kcd$K1)
    K2.inv.root=sym.inv.root(S.kcd$K2)
    X.whit=tcrossprod(kronecker(K2.inv.root,K1.inv.root),X)
    test.stat=(RSpectra::svds(X.whit,1)$d)^2/n
  }

  y=p/n
  E.plus=(1+sqrt(y))^2
  gamma0=(sqrt(y)/(1+sqrt(y))^4)^(1/3)
  test.stat=gamma0*n^(2/3)*(test.stat-E.plus)

  # Monte-Carlo simulations of null test statistics
  message("Simulating the null test statistics.")
  null.stat=large.eig.null(n,p1,p2,center=FALSE,trans=TRUE,samp.num=samp.num,iter=iter)

  # Monte-Carlo based empirical power
  para.pval=mean(test.stat<null.stat)
  # Nonparametric power by comparing the test statistic against the Tracy-Widom law.
  nonpara.pval=1-RMTstat::ptw(test.stat,beta=1)

  return(list(test.stat=test.stat,null.stat=null.stat,para.pval=para.pval,nonpara.pval=nonpara.pval))

}


#' Permutation-based (approximately) nonparametric power of the test based on the largest eigenvalue of the sample core
#'
#' Evaluate permutation-based (approximately) nonparametric power of the test based on non-transformed \eqn{\lambda_1 (\hat{C})} \eqn{n} i.i.d. random matrices generated according to \eqn{N_{p_1 \times p_2} (0, \Sigma)} for the sample core \eqn{\hat{C}} with given \eqn{\Sigma} (specified in \code{sigma}).
#' A permutation approach is employed to reduce the effect of a data-generating distribution (see Section 5.4 of Sung and Hoff (2025)).
#' One obtains the test statistic based on this data, and compares it to test statistics generated by the permutation.
#' After computing the Kronecker-core decomposition of the sample covariance matrix of the data (see Hoff et al. (2023)), one whitens the data through its Kronecker component.
#' Then randomly permute the entries of the whitened data and compute the test statistic of each permuted data for \code{perm.iter} times.
#' One consequently obtains a p-value by comparing the test statistic based on the original data to these permutation based test statistics.
#' Given a level \eqn{\alpha \in (0,1)} (specified in \code{alpha}), the null hypothesis of separability is rejected if the p-value is smaller than \eqn{\alpha}.
#' Finally, repeating this procedure for \code{iter} times, one obtains an approximately nonparametric power by the proportion of p-values smaller than \eqn{\alpha}.
#' If the mean is assumed to be known, you may not center the data (\code{center=FALSE}). Otherwise, you should center the data (\code{center=TRUE}).
#'
#' @param n the sample size.
#' @param p1 the row dimension.
#' @param p2 the column dimension.
#' @param sigma the population covariance matrix.
#' @param alpha the level of the test.
#' @param center logical, whether to center the data or not; TRUE by default.
#' @param iter the number of iterations to simulate data and obtain p-values based on a permutation; 1000 by default.
#' @param n.iter the unit number at which to print the number of current iterations; 10 by default.
#' @param perm.iter the number of permutations; 100 by default.
#'
#' @return \code{large.eig.power.perm} returns a list of the following elements:
#' \describe{
#' \item{test.stat}{the vector of \code{iter} Monte-Carlo simulated test statistics under \eqn{N_{p_1 \times p_2}(0, \code{sigma})};}
#' \item{p.val}{the vector of p-values for each test statistic in \code{test.stat} evaluated by comparing it against \code{perm.iter} permutation-based test statistics;}
#' \item{perm.power}{the proportion of the values of \code{p.val} smaller than \code{alpha}.}
#' }
#'
#' @author Bongjung Sung
#'
#' @examples
#' p1=10; p2=12; n=200
#'
#' set.seed(100)
#' para.list=pi.rank2.core(p1,p2,lambda.gen=FALSE)
#'
#' lambda=1-(0.84/(120/2+0.84))
#' Sigma=pi.core(para.list,lambda0=lambda)
#' large.eig.power.perm(n,p1,p2,Sigma,center=FALSE,iter=20,n.iter=10,perm.iter=10)
#'
#' @references
#' Sung, B. and Hoff, P. (2025). Testing Separability of High-Dimensional Covariance Matrices.
#' arXiv preprint arXiv:2506.17463.
#'
#' Hoff, P. and McCormack, A. and Zhang A. R. (2023). Core shrinkage covariance estimation for matrix-variate data.
#' J. R. Stat. Soc., Ser. B, Stat. Methodol. 85:1659--1679.
#'
#' @import RSpectra
#' @import covKCD
#' @import rTensor
#' @export
large.eig.power.perm=function(n,p1,p2,sigma,alpha=0.05,center=TRUE,iter=1000,n.iter=10,perm.iter=100){

  p=p1*p2

  if(ncol(sigma)!=p){
    stop("Incorrectly specified covariance matrix: the dimension should match with the data.")
  }

  # symmetric root of covariance matrix
  sigma.root=sym.root(sigma)

  test.stat=numeric(length=iter); p.val=numeric(length=iter)

  for(i in 1:iter){

    dat=crossprod(sigma.root,matrix(rnorm(n*p),ncol=n))
    dat=array(dat,dim=c(p1,p2,n))

    if(center==TRUE){
      dat=apply(dat,c(1,2),FUN=scale,scale=FALSE)
    }

    dat=matrix(dat,ncol=n)
    S=tcrossprod(dat,dat)/n
    S.kcd=covKCD::covKCD(S,p1,p2)

    test.stat[i]=RSpectra::eigs_sym(S.kcd$C,1)$values

    K1.inv.root=sym.inv.root(S.kcd$K1)
    K2.inv.root=sym.inv.root(S.kcd$K2)

    dat=array(dat,dim=c(p1,p2,n)); dat=aperm(dat,perm=c(3,1,2))
    dat=rTensor::as.tensor(dat)
    dat=rTensor::ttm(dat,K1.inv.root,m=2); dat=rTensor::ttm(dat,K2.inv.root,m=3)
    dat=dat@data

    test.stat.perm=numeric(length=perm.iter)

    for(j in 1:perm.iter){
      dat.perm=matrix(sample(dat),ncol=n)
      S.perm=tcrossprod(dat.perm,dat.perm)/n
      S.perm=covKCD::covKCD(S.perm,p1,p2)$C
      test.stat.perm[j]=RSpectra::eigs_sym(S.perm,1)$values
    }

    p.val[i]=mean(test.stat[i]<test.stat.perm)

    if(i%%n.iter==0){
      message(i,"th iteration done.",sep="")
    }

  }

  # computing power
  perm.power=mean(p.val<alpha)

  return(list(test.stat=test.stat,p.val=p.val,perm.power=perm.power))

}


#' Permutation-based (approximately) nonparametric power of the test based on the largest eigenvalue of the sample core with the given data
#'
#' Evaluate permutation-based (approximately) nonparametric power of the test based on non-transformed \eqn{\lambda_1 (\hat{C})} with the tensor data, \eqn{Y \in \mathbb{R}^{n \times p_1 \times p_2}}.
#' A permutation approach is employed to reduce the effect of a data-generating distribution (see Section 5.4 of Sung and Hoff (2025)).
#' One obtains the test statistic based on the given data (\code{dat}), and compares it to test statistics generated by the permutation.
#' After computing the Kronecker-core decomposition of the sample covariance matrix of the data (see Hoff et al. (2023)), one whitens the data through its Kronecker component.
#' Then randomly permute the entries of the whitened data and compute the test statistic of each permuted data for \code{perm.iter} times.
#' One consequently obtains a p-value by comparing the test statistic based on the original data to these permutation based test statistics.
#' If the mean is assumed to be known, you may not center the data (\code{center=FALSE}). Otherwise, you should center the data (\code{center=TRUE}).
#'
#' @param dat the \eqn{n \times p1 \times p2} data tensor (sample x row x column).
#' @param center logical, whether to center the data or not; TRUE by default.
#' @param perm.iter the number of permutations; 1000 by default.
#' @param n.iter the unit number at which to print the number of current permutations; 10 by default.
#'
#' @return \code{large.eig.power.dat.perm} returns a list of the following elements:
#' \describe{
#' \item{test.stat}{the computed test statistic based on \code{dat};}
#' \item{p.val}{the p-value by comparing \code{test.stat} against \code{perm.iter} permutation-based test statistics.}
#' }
#'
#' @author Bongjung Sung
#'
#' @examples
#' p1=10; p2=12; r=4; n=150
#' p=p1*p2
#'
#' set.seed(100)
#' para.list=pi.rank_r.core(p1,p2,r,lambda.gen=FALSE)
#'
#' # local alternative
#' Sigma=pi.core(para.list,lambda0=0.8)
#' Sigma.root=sym.root(Sigma)
#' dat=crossprod(Sigma.root,matrix(rnorm(n*p),ncol=n))
#' dat=array(dat,dim=c(p1,p2,n))
#' dat=aperm(dat,perm=c(3,1,2))
#' large.eig.power.dat.perm(dat,center=FALSE,perm.iter=20)
#'
#' @references
#' Sung, B. and Hoff, P. (2025). Testing Separability of High-Dimensional Covariance Matrices.
#' arXiv preprint arXiv:2506.17463.
#'
#' Hoff, P. and McCormack, A. and Zhang A. R. (2023). Core shrinkage covariance estimation for matrix-variate data.
#' J. R. Stat. Soc., Ser. B, Stat. Methodol. 85:1659--1679.
#'
#' @import RSpectra
#' @import covKCD
#' @import rTensor
#' @export
large.eig.power.dat.perm=function(dat,center=TRUE,perm.iter=1000,n.iter=10){

  # dimension of data
  dat.dim=dim(dat)
  n=dat.dim[1]; p1=dat.dim[2]; p2=dat.dim[3]; p=p1*p2

  # computing the test statistic

  S=dat2cov(dat,center=center)
  S.kcd=covKCD::covKCD(S,p1,p2)

  test.stat=RSpectra::eigs_sym(S.kcd$C,1)$values

  K1.inv.root=sym.inv.root(S.kcd$K1); K2.inv.root=sym.inv.root(S.kcd$K2)

  dat=rTensor::as.tensor(dat)
  dat=ttm(dat,K1.inv.root,m=2); dat=ttm(dat,K2.inv.root,m=3)
  dat=dat@data

  test.stat.perm=numeric(length=perm.iter)

  for(i in 1:perm.iter){

    dat.perm=matrix(sample(dat),ncol=n)
    S.perm=tcrossprod(dat.perm,dat.perm)/n
    S.perm=covKCD::covKCD(S.perm,p1,p2)$C
    test.stat.perm[i]=RSpectra::eigs_sym(S.perm,1)$values

    if(i%%n.iter==0){
      message(i,"th permutation done.",sep="")
    }

  }

  p.val=mean(test.stat<test.stat.perm)

  return(list(test.stat=test.stat,p.val=p.val))

}
