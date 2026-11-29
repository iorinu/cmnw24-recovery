"""packed GPU 配列用。積と累積の各段階で mod q を取り overflow を防ぐ。"""
from .cuda_backend import _MUL_KERNEL

SOURCE = _MUL_KERNEL + r'''
typedef unsigned long long U;
extern "C" __global__ void matrix(const U* a, const U* b, U* o,
 U q, int bits, U c, int d, int m, int n, int inner, int begin, int end, int bt) {
 U tid = (U)blockIdx.x*blockDim.x+threadIdx.x;
 if(tid >= (U)m*n*d) return;
 int coeff=tid%d, col=(tid/d)%n, row=tid/(n*d);
 U acc=begin==0?0:o[tid];
 for(int h=begin;h<end;h++) {
   for(int i=0;i<d;i++) {
     int j=coeff-i; bool neg=j<0; if(neg)j+=d;
     U x=a[((U)row*inner+h)*d+i];
     U y=b[(bt?((U)col*inner+h):((U)h*n+col))*d+j];
     U term=mul_mod_exact(x,y,q,bits,c);
     acc=neg?sub_mod(acc,term,q):add_mod(acc,term,q);
   }
 }
 o[tid]=acc;
}
extern "C" __global__ void gadget(const U* s,U* o,U q,int bits,U c,
 int d,int alpha,U delta,U count,int inverse) {
 U t=(U)blockIdx.x*blockDim.x+threadIdx.x;
 if(t>=count*d) return;
 U elem=t/d; int coeff=t%d;
 if(inverse) {
   U x=s[t];
   for(int k=0;k<alpha;k++) {o[(elem*alpha+k)*d+coeff]=x%delta; x/=delta;}
 } else {
   U acc=0,power=1;
   for(int k=0;k<alpha;k++) {
     acc=add_mod(acc,mul_mod_exact(power,s[(elem*alpha+k)*d+coeff],q,bits,c),q);
     power=mul_mod_exact(power,delta,q,bits,c);
   }
   o[t]=acc;
 }
}
extern "C" __global__ void project(const unsigned char* P,const U* e,U* o,
 U q,int lam,int width,int blocks) {
 int tid=blockIdx.x*blockDim.x+threadIdx.x;
 if(tid>=blocks*lam)return;
 int b=tid/lam, t=tid%lam; U acc=0;
 for(int w=0;w<width;w++) {
   int s=(int)P[t*width+w]-1; U x=e[(U)b*width+w];
   if(s>0)acc=add_mod(acc,x,q); else if(s<0)acc=sub_mod(acc,x,q);
 }
 o[tid]=acc;
}
extern "C" __global__ void bp(const unsigned char* P,const U* B,U* o,
 U q,int lam,int width,int rows) {
 int tid=blockIdx.x*blockDim.x+threadIdx.x;
 if(tid>=rows*width)return;
 int row=tid/width,w=tid%width; U acc=0;
 for(int t=0;t<lam;t++) {
   int s=(int)P[t*width+w]-1; U x=B[row*lam+t];
   if(s>0)acc=add_mod(acc,x,q); else if(s<0)acc=sub_mod(acc,x,q);
 }
 o[tid]=acc;
}
extern "C" __global__ void eliminate(U* a,const U* pivot,const U* factors,
 U q,int bits,U c,int d,int rows,int cols,int piv) {
 U t=(U)blockIdx.x*blockDim.x+threadIdx.x;
 if(t>=(U)rows*cols*d)return;
 int coeff=t%d,col=(t/d)%cols,row=t/(cols*d);
 if(row==piv)return;
 U acc=0;
 for(int i=0;i<d;i++) {
   int j=coeff-i;bool neg=j<0;if(neg)j+=d;
   U term=mul_mod_exact(factors[row*d+i],pivot[col*d+j],q,bits,c);
   acc=neg?sub_mod(acc,term,q):add_mod(acc,term,q);
 }
 a[t]=sub_mod(a[t],acc,q);
}
'''
