// Independent GMP replay. Matrices are reconstructed from the End Matter columns.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using Z = mpz_class;
using Q = mpq_class;
using Matrix = std::vector<std::vector<Z>>;
using Point = std::array<Z,3>;
Matrix zeros(int n) { return Matrix(n,std::vector<Z>(n)); }
void require(bool x,const std::string& msg) { if(!x) throw std::runtime_error(msg); }
template<class T> T read() { T x; if(!(std::cin>>x)) throw std::runtime_error("truncated input"); return x; }

const int data[3][3][14] = {
  {{0,1,0,0,1,1,1,1,0,1,1,1,1,0},{-1,0,2,1,2,0,-1,0,0,0,-1,-1,1,1},
   {2,0,-1,0,1,0,1,-1,1,-1,-2,1,0,0}},
  {{0,1,1,0,1,1,1,1,0,1,1,0,1,0},{0,-1,0,-1,0,-1,0,0,1,1,-1,2,2,1},
   {1,-2,0,2,-1,1,0,-1,0,0,1,-1,1,0}},
  {{1,2,2,0,1,1,3,0,1,-1,0,0,0,1},{0,1,1,1,0,3,-1,1,1,1,0,0,1,0},
   {0,-1,-1,0,2,0,5,1,0,-1,1,1,1,0}}
};
Matrix table() {
  Matrix p=zeros(27);
  for(int n=0;n<14;n++){
    std::array<int,27> v; int norm=0;
    for(int l=0;l<27;l++){
      v[l]=data[0][l/9][n]*data[1][l/3%3][n]*data[2][l%3][n];
      norm+=v[l]*v[l];
    }
    require(norm>0 && 2520%norm==0,"local denominator");
    for(int i=0;i<27;i++) for(int j=0;j<27;j++) p[i][j]+=(2520/norm)*v[i]*v[j];
  }
  return p;
}
int physical(int cut,int i,int a) {
  if(cut==0)return 9*i+a;
  if(cut==1)return 9*(a/3)+3*i+(a%3);
  return 3*a+i;
}
Matrix readUpper(int n){
  auto a=zeros(n);
  for(int i=0;i<n;i++)for(int j=i;j<n;j++)a[j][i]=a[i][j]=read<Z>();
  return a;
}
bool positive(Matrix a){
  int n=a.size(); Z old=1;
  for(int k=0;k<n;k++){
    const Z pivot=a[k][k];
    if(pivot<=0)return false;
    for(int i=k+1;i<n;i++)for(int j=i;j<n;j++){
      Z v=pivot*a[i][j]-a[k][i]*a[k][j];
      mpz_divexact(a[i][j].get_mpz_t(),v.get_mpz_t(),old.get_mpz_t());
    }
    old=pivot;
  }
  return true;
}

struct Cube {
  int cut,axis; const Matrix &p; Q lower; int leaves=0;
  bool test(const Point& x,const Point& y) const {
    auto a=zeros(9);
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
      Z w=x[i]*y[j];
      for(int r=0;r<9;r++)for(int s=r;s<9;s++)
        a[r][s]+=w*p[physical(cut,i,r)][physical(cut,j,s)];
    }
    Z xy=0;for(int i=0;i<3;i++)xy+=x[i]*y[i];
    for(int r=0;r<9;r++)for(int s=r;s<9;s++)
      a[r][s]=a[r][s]*lower.get_den()-(r==s?Z(2520*xy*lower.get_num()):Z(0));
    return positive(a);
  }
  void visit(const Z& fixed,const Z& x,const Z& y,int depth){
    require(depth<=150,"uncovered projective square");
    std::array<Point,4> v;
    for(int t=0;t<4;t++){
      v[t][axis]=fixed;
      v[t][(axis+1)%3]=x+2*(t/2); v[t][(axis+2)%3]=y+2*(t%2);
    }
    bool ok=true;
    for(int i=0;i<4&&ok;i++)for(int j=i;j<4&&ok;j++)ok=test(v[i],v[j]);
    if(ok){leaves++;return;}
    for(int i=0;i<2;i++)for(int j=0;j<2;j++)visit(2*fixed,2*x+2*i,2*y+2*j,depth+1);
  }
};
void canonical(const Matrix& p){
  for(int k=0;k<3;k++){
    Q lo=read<Q>(),hi=read<Q>(); require(0<lo && lo<hi,"invalid epsilon");
    Point u; std::array<Z,9> v; for(auto& z:u)z=read<Z>();for(auto& z:v)z=read<Z>();
    std::array<Z,27> t;Z dot=0,norm=0;
    for(int i=0;i<3;i++)for(int j=0;j<9;j++)t[physical(k,i,j)]=u[i]*v[j];
    for(int i=0;i<27;i++){
      norm+=t[i]*t[i];for(int j=0;j<27;j++)dot+=t[i]*p[i][j]*t[j];
    }
    require(norm>0 && dot*hi.get_den()<=2520*norm*hi.get_num(),"Rayleigh upper");
    int leaves=0;
    for(int a=0;a<3;a++){Cube c{k,a,p,lo};c.visit(1,-1,-1,0);leaves+=c.leaves;}
    std::cout<<"canonical cut "<<k<<" square leaves "<<leaves<<"\n";
  }
}

std::vector<std::vector<int>> tuples(int n){
  std::vector<std::vector<int>> t(1);
  for(int r=0;r<n;r++){
    std::vector<std::vector<int>> next;
    for(auto v:t)for(int i=0;i<3;i++){auto q=v;q.push_back(i);next.push_back(q);}
    t=std::move(next);
  }
  return t;
}
struct Label {std::vector<int> u;int a;};
void witness(const Matrix& p){
  int copies=read<int>(), nc=read<int>(); Q expected=read<Q>(); auto w=readUpper(27);
  require(copies>=2&&copies<=4,"copy count");
  Z tr=0,overlap=0;
  for(int i=0;i<27;i++){tr+=w[i][i];for(int j=0;j<27;j++)overlap+=w[i][j]*p[i][j];}
  Q a(2520*tr-overlap,13*2520),b(tr,27);
  a.canonicalize();b.canonicalize();
  require(a<0&&b>0&&(-a/(b-a))==expected,"witness crossing");
  std::map<std::vector<int>,int> orbit;
  for(auto t:tuples(copies))if(std::is_sorted(t.begin(),t.end())){int next=orbit.size();orbit[t]=next;}
  auto index=[&](Label z){std::sort(z.u.begin(),z.u.end());return 9*orbit.at(z.u)+z.a;};
  for(int n=0;n<nc;n++){
    int cut=read<int>(); require(0<=cut&&cut<3,"cut");auto rem=zeros(9*orbit.size());
    for(auto prefix:tuples(copies-1))for(int i=0;i<27;i++)for(int j=0;j<27;j++){
      auto x=prefix,y=prefix;x.push_back(i/9);y.push_back(j/9);
      rem[index({x,i%9})][index({y,j%9})]+=w[physical(cut,i/9,i%9)][physical(cut,j/9,j%9)];
    }
    for(int which=0;which<copies;which++){
      int tx=which==0?0:(which==3?2:1); bool tv=which==0||which==2;
      std::vector<Label> labels;
      for(auto t:tuples(copies))
        if(std::is_sorted(t.begin(),t.begin()+tx) && std::is_sorted(t.begin()+tx,t.end()))
          for(int j=0;j<9;j++)labels.push_back({t,j});
      const int sz=labels.size(); auto gram=readUpper(sz);
      require(positive(gram),"transposed Gram");
      for(int i=0;i<sz;i++)for(int j=0;j<sz;j++){
        Label x=labels[i],y=labels[j];
        for(int r=0;r<tx;r++)std::swap(x.u[r],y.u[r]);
        if(tv)std::swap(x.a,y.a);
        rem[index(x)][index(y)]-=gram[i][j];
      }
    }
    for(size_t i=0;i<rem.size();i++)for(size_t j=0;j<i;j++)require(rem[i][j]==rem[j][i],"Hermiticity");
    require(positive(rem),"remaining Gram");
  }
  std::cout<<"complex Gram certificate "<<copies<<" "<<expected<<"\n";
}
void pure(const Matrix& p){
  Z scale=read<Z>(),coef=read<Z>(); Q s=read<Q>(),t=read<Q>();
  require(scale>0&&coef>0&&s>=0&&27*s/(13+27*s)==t,"primal normalization");
  int mask=read<int>(),atoms=read<int>(),blocks=read<int>();auto total=zeros(27);
  auto cutOK=[&](int k){require(0<=k&&k<3&&(mask&(1<<k)),"bad cut");};
  for(int n=0;n<atoms;n++){
    int k=read<int>(),m=read<int>();cutOK(k);require(m==3||m==6,"ray dimension");
    std::vector<Z> u(6),v(18);for(int j=0;j<m;j++)u[j]=read<Z>();for(int j=0;j<3*m;j++)v[j]=read<Z>();
    std::array<Z,27> x,y;
    for(int i=0;i<3;i++)for(int j=0;j<9;j++){
      int l=physical(k,i,j);
      x[l]=u[i]*v[j]-u[3+i]*v[9+j];y[l]=u[i]*v[9+j]+u[3+i]*v[j];
    }
    for(int i=0;i<27;i++)for(int j=0;j<27;j++)total[i][j]+=coef*(x[i]*x[j]+y[i]*y[j]);
  }
  for(int n=0;n<blocks;n++){
    int k=read<int>();cutOK(k);Point u;for(auto& z:u)z=read<Z>();
    auto b=readUpper(9);require(positive(b),"reserve PSD");
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int a=0;a<9;a++)for(int c=0;c<9;c++)
      total[physical(k,i,a)][physical(k,j,c)]+=u[i]*u[j]*b[a][c];
  }
  for(int i=0;i<27;i++)for(int j=0;j<27;j++){
    Z d=i==j?2520:0;
    require(2520*s.get_den()*total[i][j]==scale*((d-p[i][j])*s.get_den()+d*s.get_num()),"primal sum");
  }
  std::cout<<"pure certificate "<<t<<"\n";
}
int main(){
  try{
    auto p=table();
    for(std::string mode;std::cin>>mode;){
      if(mode=="canonical")canonical(p);
      else if(mode=="witness")witness(p);
      else if(mode=="pure")pure(p);
      else throw std::runtime_error("bad record");
    }
  }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
