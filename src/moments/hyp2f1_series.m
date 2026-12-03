function hf= hyp2f1_series (a,b,c,x)

%
%       ====================================================
%       Purpose: Compute hypergeometric function F(a,b,c,x)
%       Input :  a --- Parameter
%                b --- Parameter
%                c --- Parameter, c <> 0,-1,-2,...
%                x --- Argument   ( x < 1 )
%       Output:  hf --- F(a,b,c,x)
%       Routines called:
%            (1) gamma for computing gamma function
%            (2) psi for computing psi function
%       ====================================================
%
%        hf= hyp2f1_series (a,b,c,x)

el=0.57721566490153286;
l0=and(c==floor(c),c<0);
l1=and(x==1,c-a-b==0);

if or(l0,l1)
   disp('The hypergeometric series is divergent')
   return
end


ll=and(a==floor(a),a<0);
mm=and(b==floor(b),b<0);
nn=and(c-a==floor(c-a),c-a<0);
oo=and(c-b==floor(c-b),c-b<0);
pp=and(c-a-b==floor(c-a-b),c-a-b>0);
qq=and(c-a-b==floor(c-a-b),c-a-b<0);
rr=not(pp);
ss=and(c>a,b<a);
ca=and(c>a,c<2*a);
cb=and(c>b,c<2*b);


if or(x==0,a==0)
   hf=1;
   return
elseif and(x==1,c>a+b)
   hf=gamma(c)*gamma(c-a-b)/(gamma(c-a)*gamma(c-b));
   return
elseif and(x==-1,c==1+a-b)
   hf=gamma(a-b+1)*gamma(a/2+1)/(gamma(a+1)*gamma(1-b+a/2));
   return
elseif or(ll,mm)
   if ll
      mn=-a;
   elseif mm
      mn=-b;
   end
   hf=1;
   r=1;
   for k=1:mn
      r=r*(a+k-1)*(b+k-1)/(k*(c+k-1))*x;
      hf=hf+r;
   end
   return
elseif or(nn,oo)
   if nn
      mn=a-c; 
   elseif oo
      mn=a-b;
   end
   hf=1;
   r=1;
   for k=1:mn
      r=r*(c-a+k-1)*(c-b+k-1)/(k*(c+k-1))*x;
      hf=hf+r;
   end
   hf=(1-x)^(c-a-b)*hf;
   return
end 
aa=a;
bb=b;
x1=x;
if x<0
   x=x/(x-1);
   if and(ss,b>0)
      a=bb;
      b=aa;
   end
   b=c-b;
end
if x>=0.75
   gm=0;
   if (c-a-b==floor(c-a-b))
      m=floor(c-a-b);
      ga=gamma(a);
      gb=gamma(b);
      gc=gamma(c);
      gam=gamma(a+m);
      gbm=gamma(b+m);
      if (m~=0)
         gm=1;
      end
      for j=1:abs(m)-1
         gm=gm*j;
     end
      rm=1;
      for j=1:abs(m)
         rm=rm*j;
      end
      r0=1;
      f0=1;
      r1=1;
      sp0=0;
      sp=0;
      if m >=0
         c0=gm*gc/(gam*gbm);
         c1=-gc*(x-1)^m/(ga*gb*rm);
         for k=1:m-1
            r0=r0*(a+k-1)*(b+k-1)/(k*(k-m))*(1-x);
            f0=f0+r0;
         end
         for k=1:m
            sp0=sp0+1/(a+k-1)+1/(b+k-1)-1/k;
         end
         f1=psi(a)+psi(b)+sp0+2*el+log(1-x);
         for k=1:250
            sp=sp+(1-a)/(k*(a+k-1))+(1-b)/(k*(b+k-1));
            sm=0;
            for j=1:m
               sm=sm+(1-a)/((j+k)*(a+j+k-1))+1/(b+j+k-1);
            end
            rp=psi(a)+psi(b)+2*el+sp+sm+log(1-x);
            r1=r1*(a+m+k-1)*(b+m+k-1)/(k*(m+k))*(1-x);
            f1=f1+r1*rp;
         end
         hf=f0*c0+f1*c1;   
      elseif m<0
         m=-m; 
         c0=gm*gc*(ga*gb*(1-x)^m); 
         c1=-(-1)^m*gc/(gam*gbm*rm); 
         for k=1:m-1 
            r0=r0*(a-m+k-1)*(b-m+k-1)/(k*(k-m))*(1-x);
            f0=f0+r0; 
         end 
         for k=1:m
            sp0=sp0+1/k; 
         end 
         f1=psi(a)+psi(b)-sp0+2*el+log(1-x); 
         for k=1:250 
            sp=sp+(1-a)/(k*(a+k-1))+(1-b)/(k*(b+k-1)); 
            sm=0; 
            for j=1:m 
               sm=sm+1/(j+k);             
            end 
            rp=psi(a)+psi(b)+2*el+sp-sm+log(1-x); 
            r1=r1*(a+k-1)*(b+k-1)/(k*(m+k))*(1-x);  
            f1=f1+r1*rp;            
         end  
         hf=f0*c0+f1*c1;         
      end     
   else
      ga=gamma(a);
      gb=gamma(b);
      gc=gamma(c);
      gca=gamma(c-a);
      gcb=gamma(c-b);
      gcab=gamma(c-a-b);
      gabc=gamma(a+b-c);
      c0=gc*gcab/(gca*gcb);
      c1=gc*gabc/(ga*gb)*(1-x)^(c-a-b);
      hf=0;
      r0=c0;
      r1=c1;
      for k=1:250
         r0=r0*(a+k-1)*(b+k-1)/(k*(a+b-c+k))*(1-x);
         r1=r1*(c-a+k-1)*(c-b+k-1)/(k*(c-a-b+k))*(1-x);
         hf=hf+r0+r1;
      end
      hf=hf+c0+c1;
   end
else
   a0=1;
   if and(ca,cb)
      a0=(1-x)^(c-a-b);
      a=c-a;
      b=c-b;
   end
   hf=1;
   r=1;
   for k=1:250
      r=r*(a+k-1)*(b+k-1)/(k*(c+k-1))*x;
      hf=hf+r;
   end
   if x1<0
      x=x1;
      c0=(1-x)^(-a);
      hf=hf*c0;
   end
   return
end
