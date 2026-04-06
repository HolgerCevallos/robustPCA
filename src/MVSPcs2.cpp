#include <RcppArmadillo.h>

using namespace arma;
using namespace Rcpp;

// This is a simple example of exporting a C++ function to R. You can
// source this function into an R session using the Rcpp::sourceCpp 
// function (or via the Source button on the editor toolbar). Learn
// more about Rcpp at:
  //
  //   http://www.rcpp.org/
  //   http://adv-r.had.co.nz/Rcpp.html
//   http://gallery.rcpp.org/
  //
  // [[Rcpp::depends(RcppArmadillo)]]
  // [[Rcpp::export]]
arma::vec rho_bisq1(arma::vec x,double cw) {
  int n = x.size();
  arma::vec out(n);
  for(int i = 0; i < n; ++i) {
    if (fabs(x[i])>cw)
      out[i]=1;
    else 
      out[i]=1-pow(1-pow(x[i]/cw,2),3);
  }
  return out;
}
// [[Rcpp::export]]
arma::vec psi_bisq1(arma::vec x, double cw){
  int n = x.size();
  arma::vec out(n);
  for(int i = 0; i < n; ++i) {
    if (fabs(x[i])>cw)
      out[i]=0;
    else 
      out[i]=6*(x[i]/pow(cw,2))*pow(1-pow(x[i]/cw,2),2);
  }
  return out;  
}
// [[Rcpp::export]]
double Mscale_bisq1(arma::vec x,double b, double cc) {
  //int n = x.size();
  double sc2 = median(abs(x)) / 0.6745;
  double sc1 = 0;
  int maxit = 2000;
  int i = 0;
  double eps = 1e-4;
  double err = 1;
  while (i<maxit && err>eps){
    i+=1;
    sc1 = sc2;
    sc2 = sc1 * mean(rho_bisq1( x/sc1 , cc) ) / b ;
    err = fabs(sc1 - sc2);
  }
  // if (cuad==1) {return pow(sc2,2);}
  return sc2;
}
// [[Rcpp::export]]
Rcpp::List findmvspcs(arma::mat x, arma::mat B, arma::rowvec mu, double s, 
                   double cc, double delsca, int N1, int N2, int Npc, double tol, bool fixed)
{
  //  cc: tuning constant for the M-scale
  //  delsca: delta for the M-scale
  // int iter = 0, it=0; // NUEVO!
  int iter; // NUEVO!
  int it=0; // NUEVO!
  int p = B.n_rows;
  //  int h = hsub.n_rows;
  int n = x.n_rows;
  int q = B.n_cols;
  double sc0,sc,s0,delta1,delta2;
  double sig; // NUEVO!
  // double sig = 0; // NUEVO!
  // arma::mat hs; // NUEVO!
  // arma::uvec x_index; 
  arma::mat xcent, xcentprov; // NUEVO!
  // arma::mat hsub, hsubcent;
  // arma::mat A; // NUEVO!
  arma::mat A(n,q); // NUEVO!
  // arma::mat aprov(q,n); // NUEVO!
  arma::mat Aprov(q,n); // NUEVO!
  arma::mat Bprov=B.t(); // NUEVO!
  arma::mat ABprov; // NUEVO!
  arma::mat Bprod; // NUEVO!
  arma::mat Aprod; // NUEVO!
  // arma::mat hsubnorm;
  arma::mat xnorm0;
  arma::mat xnorm;
  arma::colvec ws;
  arma::colvec ws_st;
  arma::colvec resid_dist;
  arma::mat Q, R; // NUEVO!
  arma::mat Bortho; // NUEVO!
  
  //  Rcpp::Rcout << "B is " << B << std::endl; 
  //  Rcpp::Rcout << "The center is " << mu << std::endl; 
  xcent=x.each_row() - mu;
  if ((N1>0) || fixed)
  {
    A = xcent*B;
    //    Rcpp::Rcout << "The scores are " << A << std::endl;
  }
  else
  {
    xcentprov = xcent.t(); // NUEVO!
    Bprod = Bprov * B; // NUEVO! Bprod = trans(B) * B; // NUEVO!
    for (int kloop = 0; kloop < n; kloop++)
    {
      //          arma::vec aprov = solve( trans(B) * B, trans(B) * hsubcent.col(kloop));
      // A.row(kloop) = trans(solve( Bprod , trans(xcent.row(kloop)*B))); // NUEVO!
      Aprov.col(kloop) = solve( Bprod , Bprov*xcentprov.col(kloop)); // NUEVO!
    }
    A = Aprov.t(); // NUEVO!
  }
  ABprov = A*Bprov; // NUEVO!
  xnorm = xcent -  ABprov; // NUEVO!
  // xnorm = xcent -  A*Bprov; // NUEVO!
  // xnorm = xcent -  A*trans(B); // NUEVO!
  resid_dist = sqrt( sum((xnorm % xnorm),1) );
  //  Rcpp::Rcout << "The distances are " << trans(resid_dist) << std::endl;
  if (s == 0) {sig = Mscale_bisq1(resid_dist,delsca,cc);}
  else {sig = s;} 
  delta1 = 1;
  s0 = s;
  
  while( ++it <= (N1+N2) && delta1>tol)
  {   
    colvec rsd = resid_dist/sig;
    colvec ome = psi_bisq1(rsd, cc); 
    //hs <- sum(ome*r.sd)
    // hs = trans(ome) * rsd; // NUEVO!
    // ws = ome / (resid_dist*hs); // NUEVO!
    // ws = ome / (resid_dist); // NUEVO!
    // ws = (ome / rsd)*pow(cc,2)/6; // NUEVO!
    ws = ome / rsd; // NUEVO!
    ws_st = ws / sum(ws);
    // mu <- apply(x, 2, weighted.mean, w=ws)
    // mu = trans(ws_st) * x; // NUEVO!
    mu = ws_st.t() * (x - ABprov ); // NUEVO!
    // mu = ws_st.t() * (x - A*Bprov ); // NUEVO!
    // mu = trans(ws_st) * (x - A*trans(B) ); // NUEVO!
    //    Rcpp::Rcout << "The center is " << mu << std::endl;
    //    Rcpp::Rcout << "The condition is " <<(!fixed & (it>N1)) << std::endl;
    if(!fixed & (it>N1))
    {
      iter = 0;
      //      sc0 = 1e10;
      //      sc0 = std::numeric_limits<double>::infinity();
      // if (s == 0) {sc0 = sig;} // NUEVO!
      // else {sc0 = s;} // NUEVO!
      sc0 = sig; // NUEVO!
      delta2 =1; // delta = 1-sc/sc0;
      // sc0 = sc;
      xcent = x.each_row() - mu; // NUEVO!
      while(++iter < Npc && delta2>tol )
      {
        xcentprov = xcent.t(); // NUEVO!
        // xcent = x.each_row() - mu; // NUEVO!
        //      Rcpp::Rcout << "The matrix is " << hsubcent << std::endl;
        try
        {
          Bprod = Bprov * Bprov.t(); // NUEVO! Bprod = trans(B) * B; // NUEVO!
          for (int kloop =0; kloop<n; kloop++)
          {
            //          arma::vec aprov = solve( trans(B) * B, trans(B) * hsubcent.col(kloop));
            // aprov.col(kloop) = solve( Bprod , trans(xcent.row(kloop)*B)); // NUEVO!
            Aprov.col(kloop) = solve( Bprod , Bprov*xcentprov.col(kloop));// NUEVO!
          } 
          //          Rcpp::Rcout << "The matrix A is " << aprov << std::endl;
          A = Aprov.t(); // NUEVO!
          //Aprod = aprov * diagmat(ws) * trans(aprov); // NUEVO!
          Aprod = Aprov * diagmat(ws) * A; // NUEVO!
          for(int jloop =0; jloop<p; jloop++) 
          {
            //B.row(jloop) = trans(solve( Aprod , aprov*diagmat(ws)*xcent.col(jloop))); // NUEVO!
            Bprov.col(jloop) = solve( Aprod , Aprov*diagmat(ws)*xcent.col(jloop)); // NUEVO!
            //          Rcpp::Rcout << "The product is " << mean(trans(B.row(jloop)*aprov)) << std::endl;
            // mu(jloop) = mean( hsub.col(jloop) - trans(B.row(jloop)*aprov)); 
          }
          ABprov = A*Bprov; // NUEVO!
          mu = ws_st.t() * (x - ABprov); // NUEVO!
          // mu = trans(ws_st) * (x - trans(B*aprov) ); // NUEVO!
          //          Rcpp::Rcout << "The matrix is " << B  << std::endl;
          //          Rcpp::Rcout << "The center in the loop is " << mu << std::endl;      
          xcent = x.each_row() - mu;
          xnorm0 = (diagmat(ws)*xcent) -  ABprov;
          // xnorm0 = (diagmat(ws)*xcent) -  trans(B*aprov); // NUEVO!
          colvec sqresid_dist0 = sum((xnorm0 % xnorm0),1);
          sc = sqrt( sum(sqresid_dist0) / n ); // why not mean??
          delta2 = 1-sc/sc0;
          sc0 = sc;
          //          Rcpp::Rcout << "The scale in the loop is " << sc << std::endl;      
        }
        catch(std::runtime_error) 
        {	
          arma::vec eigval;
          arma::mat eigvec;
          mu = ws_st.t() * x; // NUEVO!
          // mu = trans(ws_st) * x; // NUEVO!
          xcent = x.each_row() - mu;
          eig_sym(eigval, eigvec, cov(xcent.t()*diagmat(ws)*xcent) );
          B = eigvec.cols(0,q-1); // NUEVO!
          // B = eigvec.cols(1,B.n_cols); // NUEVO!
          Bprov=B.t(); // NUEVO!
          A = xcent*B;
          iter=Npc;
        }
      }
      // A = trans(aprov); // NUEVO!
    }
    else
    {
      xcent=x.each_row() - mu;
      A = xcent*B;
      //      Rcpp::Rcout << "xcent is " << xcent.row(0)  << std::endl;
      //      Rcpp::Rcout << "xcent is " << xcent  << std::endl;
      //      Rcpp::Rcout << "B is " << B  << std::endl;
      //      Rcpp::Rcout << "A is " << A.row(1)  << std::endl;
      // A = (x.each_row() - mu) * B;
      //      Rcpp::Rcout << "The first row is " << A  << std::endl;
    }
    ABprov = A*Bprov; // NUEVO!
    xnorm = xcent -  ABprov; // NUEVO!
    // xnorm = xcent -  A * Bprov; // NUEVO!
    // xnorm = xcent -  A * trans(B); // NUEVO!
    //    Rcpp::Rcout << "xnorm is " << xnorm.row(0)  << std::endl;
    resid_dist = sqrt( sum((xnorm % xnorm),1) );
    sig = Mscale_bisq1(resid_dist,delsca,cc);
    //    Rcpp::Rcout << "dist is " << sqresid_dist  << std::endl;
    if (N1==0 && s!=0)
    {
      //      Rcpp::Rcout << "B is " << B << std::endl;   
      s = sig; 
      delta1 = 1-s/s0;
      s0 = s;
      //      Rcpp::Rcout << "The scale is " << s << std::endl;      
    }
  }
  if(s==0)
  {
    s = sig; 
  }
  //  return(B);
  if(fixed){ // NUEVO!
    Bortho = B; // NUEVO!
  } 
  else // NUEVO!
  { 
    B = Bprov.t(); // NUEVO!
    qr_econ(Q,R,B); // NUEVO!
    Bortho = Q; // NUEVO!
  }
  
  A = (x.each_row() - mu)*Bortho; // NUEVO!
  
  return Rcpp::List::create(Rcpp::Named("Bmat") = B, Rcpp::Named("Borthomat") = Bortho, Rcpp::Named("mu") = mu, Rcpp::Named("scale") = s,
  // return Rcpp::List::create(Rcpp::Named("Bmat") = mu
  // Rcpp::Named("weights") = ws, Rcpp::Named("weightst") = ws_st);
  Rcpp::Named("Amat") = A); // NUEVO!
}

// You can include R code blocks in C++ files processed with sourceCpp
// (useful for testing and development). The R code will be automatically 
// run after the compilation.
//
  