#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
constexpr double pi=M_PI;
double sq(double x){return x*x;}

int main(int argc,char**argv){
 int id=atoi(argv[1]),t=atoi(argv[2]);bool test=argc>4;
 int n=test?8:(id==6075?4:8192);vector<string> rows(n);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++){
  mt19937_64 gen(((uint64_t)id<<32)+((uint64_t)t<<24)+i);
  uniform_real_distribution<double> uni; normal_distribution<double> norm;
  auto U=[&](){return uni(gen);};auto G=[&](){return norm(gen);};
  ostringstream s;s<<setprecision(11)<<'[';int col=0;
  auto put=[&](double a){if(col++)s<<',';s<<a;};

 if(id==6075){
 int n=3+(i%4)+4*t,N=1<<n,cp=0,nc=0,bc=0;long long F=0,H=0;
 for(int x=0;x<N;x++){int y=0;for(int j=0;j<n;j++)y=2*y+((x>>j)&1);
 int a=x,b=x;bool prim=true;
 for(int j=0;j<n;j++){int r=((unsigned(x)<<j)|(x>>(n-j)))&(N-1),s=((unsigned(y)<<j)|(y>>(n-j)))&(N-1);
 if(x==r){F++;if(j)prim=false;}if(x==s)H++;
 a=min(a,r);b=min({b,r,s});}
 cp+=prim;nc+=x==a;bc+=x==b;}
 for(double x:{double(n),double(cp),double(nc),double(bc),nc-F/double(n),bc-(F+H)/(2.*n)})put(x);
 }else if(id==4098){
 double p[3],q[3],P=0,Q=0;for(int j=0;j<3;j++){P+=p[j]=exp(2*G());Q+=q[j]=p[j]*exp(2*G());}
 for(int j=0;j<3;j++){p[j]/=P;q[j]/=Q;}
 int R=test?64:32768,N=16<<t;double b=0,c=0,d=0;
 for(int j=0;j<R;j++){int l=binomial_distribution<int>(N,p[0])(gen),m=binomial_distribution<int>(N-l,p[1]/(p[1]+p[2]))(gen);
 int counts[]={l,m,N-l-m};double W=0,H=0;
 for(int k=0;k<3;k++){W+=counts[k]*q[k]/p[k];H+=counts[k]*sq(q[k]/p[k]);}
 double err=l*q[0]/(p[0]*W)-q[0];b+=err;c+=sq(err);d+=W*W/H;}
 for(double x:{p[0],q[0],q[0]-p[0],b/R,sqrt(c/R),d/R})put(x);
 }else{
 double a=.5+.5*t,T=0,R=0,V=0,D=0,h[8];for(double &x:h){x=exp(a*G());T+=x;V+=x*x;}
 for(int j=0;j<8;j++){R+=h[7-j];D+=abs(h[j]-h[7-j]);}
 for(double x:{a,T,1/T,D/(2*T),abs(T-R),V})put(x);}
  rows[i]=s.str()+"]";
 }
 ofstream f(argv[3]);f<<R"({"pc":)"<<id<<R"(,"task":)"<<t<<R"(,"columns":["A","B","C","D","E","F"],"rows":[)";
 for(int i=0;i<n;i++)f<<(i?",":"")<<rows[i];f<<"]}\n";
}
