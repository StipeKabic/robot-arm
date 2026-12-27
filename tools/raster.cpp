// Orthographic software renderer for technical illustrations: z-buffer, section caps, crease lines, ambient occlusion.
// stdin: header + meshes (little endian floats/ints), stdout: raw RGB.
#include <cstdio>
#include <cmath>
#include <vector>
#include <cstdint>
#include <algorithm>
#include <thread>
using namespace std; struct V{float x,y,z;}; static V operator-(V a,V b){return{a.x-b.x,a.y-b.y,a.z-b.z};} static V operator+(V a,V b){return{a.x+b.x,a.y+b.y,a.z+b.z};} static V operator*(V a,float k){return{a.x*k,a.y*k,a.z*k};}
static float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;} static V cr(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};} static V nrm(V a){float l=sqrt(dot(a,a));return l>0?a*(1/l):V{0,0,1};}
template<class T> T rd(){T t; if(fread(&t,sizeof t,1,stdin)!=1) exit(1); return t;}
int main(){
  int W=rd<int>(),H=rd<int>(),S=rd<int>(); float M[9]; for(float&m:M) m=rd<float>(); V f=rd<V>(); float sc=rd<float>(); int hasclip=rd<int>(); V cp=rd<V>(),cn=rd<V>(); float edge=rd<float>(),bg=rd<float>(); int nm=rd<int>();
  int w=W*S,h=H*S; vector<float> Z(w*h,-1e30f); vector<V> C(w*h,{bg,bg,bg}),N(w*h,{0,0,1}); vector<int> I(w*h,-1); vector<uint8_t> cap(w*h,0);
  float px=h/(2*sc);
  for(int k=0;k<nm;k++){ V col=rd<V>(),ccol=rd<V>(); int noclip=rd<int>(),nv=rd<int>(),nt=rd<int>(),hc=rd<int>(); vector<V> P(nv),Q(nv),vn(nv,{0,0,0}),vc; if(fread(P.data(),12,nv,stdin)!=(size_t)nv) return 1; if(hc){vc.resize(nv); if(fread(vc.data(),12,nv,stdin)!=(size_t)nv) return 1;} vector<int> T(3*nt); if(fread(T.data(),4,3*nt,stdin)!=(size_t)3*nt) return 1;
    for(int i=0;i<nt;i++){V a=P[T[3*i]],b=P[T[3*i+1]],c=P[T[3*i+2]]; V n=cr(b-a,c-a); for(int j=0;j<3;j++) vn[T[3*i+j]]=vn[T[3*i+j]]+n;}
    for(int i=0;i<nv;i++){V d=P[i]-f; Q[i]={M[0]*d.x+M[1]*d.y+M[2]*d.z,M[3]*d.x+M[4]*d.y+M[5]*d.z,M[6]*d.x+M[7]*d.y+M[8]*d.z}; V n=nrm(vn[i]); vn[i]={M[0]*n.x+M[1]*n.y+M[2]*n.z,M[3]*n.x+M[4]*n.y+M[5]*n.z,M[6]*n.x+M[7]*n.y+M[8]*n.z};}
    for(int i=0;i<nt;i++){ int a=T[3*i],b=T[3*i+1],c=T[3*i+2]; float x0=w/2.f+Q[a].x*px,y0=h/2.f-Q[a].y*px,x1=w/2.f+Q[b].x*px,y1=h/2.f-Q[b].y*px,x2=w/2.f+Q[c].x*px,y2=h/2.f-Q[c].y*px; float A=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0); if(fabs(A)<1e-9) continue; bool back=A>0;
      int xa=max(0,(int)floor(min({x0,x1,x2}))),xb=min(w-1,(int)ceil(max({x0,x1,x2}))),ya=max(0,(int)floor(min({y0,y1,y2}))),yb=min(h-1,(int)ceil(max({y0,y1,y2})));
      for(int y=ya;y<=yb;y++) for(int x=xa;x<=xb;x++){ float X=x+.5f,Y=y+.5f; float u=((x1-X)*(y2-Y)-(x2-X)*(y1-Y))/A,v=((x2-X)*(y0-Y)-(x0-X)*(y2-Y))/A,t=1-u-v; if(u<-1e-5||v<-1e-5||t<-1e-5) continue; float z=u*Q[a].z+v*Q[b].z+t*Q[c].z; int q=y*w+x; if(z<=Z[q]) continue;
        if(hasclip&&!noclip){V p=P[a]*u+P[b]*v+P[c]*t; if(dot(p-cp,cn)>0) continue;}
        Z[q]=z; I[q]=k; if(back&&hasclip&&!noclip){cap[q]=1; C[q]=ccol; N[q]={M[0]*cn.x+M[1]*cn.y+M[2]*cn.z,M[3]*cn.x+M[4]*cn.y+M[5]*cn.z,M[6]*cn.x+M[7]*cn.y+M[8]*cn.z}; }
        else {cap[q]=0; C[q]=hc?vc[a]*u+vc[b]*v+vc[c]*t:col; V n=nrm(vn[a]*u+vn[b]*v+vn[c]*t); if(n.z<0) n=n*-1; N[q]=n;} } } }
  vector<V> O(w*h); V L1=nrm({-.45f,.75f,.65f}),L2=nrm({.8f,.1f,.5f}); float R=.035f*h, dz=.06f*sc;
  auto work=[&](int r0,int r1){ for(int y=r0;y<r1;y++) for(int x=0;x<w;x++){ int q=y*w+x; if(I[q]<0){O[q]=C[q];continue;} V c=C[q]; float ed=0; int d=max(1,S/2);
      for(int s=0;s<4;s++){int xx=x+(s==0)*d-(s==1)*d,yy=y+(s==2)*d-(s==3)*d; if(xx<0||yy<0||xx>=w||yy>=h) continue; int p=yy*w+xx; if(I[p]!=I[q]) ed=max(ed,Z[q]>Z[p]?1.f:.0f); else if(cap[p]!=cap[q]) ed=max(ed,.8f); else if(dot(N[p],N[q])<.8f) ed=max(ed,.55f); else if(!cap[q]&&fabs(Z[p]-Z[q])*px>6.f/max(.15f,N[q].z)) ed=max(ed,.8f);}
      if(cap[q]) {O[q]=c*(1-ed*edge); continue;}
      float ao=0; int ns=20; float z0=Z[q]; for(int s=0;s<ns;s++){float an=s*2.39996f+((x*7+y*13)%16)*.3927f,rr=R*sqrt((s+.5f)/ns); int xx=x+(int)(cos(an)*rr),yy=y+(int)(sin(an)*rr); if(xx<0||yy<0||xx>=w||yy>=h) continue; float g=Z[yy*w+xx]-z0; float sl=(N[q].x*(xx-x)-N[q].y*(yy-y))/px/max(.2f,N[q].z); g+=sl; if(g>.004f*sc) ao+=1.f/(1+g*g/(dz*dz)*.6f);} ao=1-.62f*ao/ns;
      V n=N[q]; float df=.46f+.42f*max(0.f,dot(n,L1))+.20f*max(0.f,dot(n,L2)); V hv=nrm(L1+V{0,0,1}); float sp=.16f*pow(max(0.f,dot(n,hv)),28.f); c=c*(df*ao)+V{sp,sp,sp}; O[q]=c*(1-ed*edge);} };
  int nt=thread::hardware_concurrency(); vector<thread> th; for(int i=0;i<nt;i++) th.emplace_back(work,h*i/nt,h*(i+1)/nt); for(auto&t:th) t.join();
  vector<uint8_t> out(W*H*3); for(int y=0;y<H;y++) for(int x=0;x<W;x++){V s{0,0,0}; for(int j=0;j<S;j++) for(int i=0;i<S;i++) s=s+O[(y*S+j)*w+x*S+i]; s=s*(1.f/(S*S)); uint8_t*o=&out[3*(y*W+x)]; o[0]=(uint8_t)(255*clamp(s.x,0.f,1.f)); o[1]=(uint8_t)(255*clamp(s.y,0.f,1.f)); o[2]=(uint8_t)(255*clamp(s.z,0.f,1.f));}
  fwrite(out.data(),1,out.size(),stdout); }
