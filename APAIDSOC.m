clear
clc
close all
rng(20020127,'twister');


tmax=10;
step=0.0001; 
tau1=0.01; 
N=ceil((tmax+tau1)/step)+1;

NN=20;
jd=4;
MM=20;
M=4;
p=0.001;
cykz=zeros(N,1);

kesa=0.25;
j1=1;
T1(j1)=0;


lambda = [0.5 1.5];
Q      = [[-2 2]; [1 -1]];
Q11=@(X) -1-2*sin(X); 
Q21=@(X) 2.1+0.3*cos(X); 
Q12=@(X) 2+0.45*sin(X); 
Q22=@(X) -1-3*cos(X); 
S      = [1 2]; 
T=zeros(1,1);
xx=zeros(1,1); 
T(1) = 0; 
u = unifrnd(min(Q11(T(1)),Q12(T(1))), max(Q21(T(1)),Q22(T(1))), 1, 1); 
i1 = 1;
ss = Q11(T(1));
while ((u > ss) && (i1 < length(Q(1,:))))
    i1=i1+1;
    ss=ss+ Q12(T(1));
end
xx(1)=i1; 
jj = 1;
while T(jj) < tmax
    T(jj+1) = T(jj)  - log(rand)/lambda(xx(jj)); 
    if xx(jj)==1
        u1 = unifrnd(min(Q11(T(jj+1)-T(jj)),Q12(T(jj+1)-T(jj))), max(Q21(T(jj+1)-T(jj)),Q22(T(jj+1)-T(jj))), 1, 1);
        i2 = 1;
        ss1 = Q11(T(jj+1)-T(jj));
    else
        u1 = unifrnd(min(Q21(T(1)),Q22(T(1))), max(Q11(T(1)),Q12(T(1))), 1, 1);
        i2 = 1;
        ss1 = Q21(T(jj+1)-T(jj));
    end
    while ((u1 > ss1) && (i2 < length(Q(xx(jj),:))))
        i2=i2+1;
        if xx(jj)==1
            ss1=ss1+Q12(T(jj+1)-T(jj));
        else
            ss1=ss1+Q22(T(jj+1)-T(jj));
        end
    end
    xx(jj+1) = i2; 
    jj=jj+1;
end

t1(1) = 0; 
yy(1) = 1;
for   qq=1:N-1
    for   jj=1:(length(T)-1)
        if T(jj)<=t1(qq) && t1(qq)<T(jj+1)
            yy(qq)=S(xx(jj));
        end
    end
    t1(qq+1)=t1(qq)+step ;
end
yy(N)=S(xx(length(T)));
figure
stairs(T,S(xx));
axis([0 tmax 0 3]);
xlabel('t');ylabel('r(t)');

if ishandle(1)
    close(1);
end

while(T1(j1)<tmax)
    T1(j1+1)=T1(j1)+unifrnd(0.35,0.50);
    T1(j1+1)=ceil(T1(j1+1)/step)*step;
    j1=j1+1;
end
T1(j1)=tmax;
kesa1=zeros(length(T1)-1,1);
for i=1:length(T1)-1
    kesa1(i)=unifrnd(kesa/1.1,kesa);
    kesa1(i)=ceil(kesa1(i)/step)*step;
end
for j1=2:length(T1)
    for i=1+ceil(T1(j1-1)/step):ceil(T1(j1-1)/step)+ceil((1-kesa1(j1-1))*(ceil(T1(j1)/step)-ceil(T1(j1-1)/step)))
        jxkz(i)=1;
    end
    for i=ceil(T1(j1-1)/step)+ceil((1-kesa1(j1-1))*(ceil(T1(j1)/step)-ceil(T1(j1-1)/step))):ceil(T1(j1)/step)
        jxkz(i)=0;
    end
end

if length(jxkz)<N
    jxkz(N)=0;
end
jxkz=jxkz(1:N);
jxkz=jxkz(:).';


zita =1.01;

jump=0;
k=1;
while (jump(k)<=tmax)
    jump=[jump;jump(k)+ exprnd(0.5)];
    k=k+1;
end
t=zeros(N,1);
t(1)=0;
for i=1:N-1
    t(i+1)=t(i)+step;
end
T=[t;jump];
TT=sort(T);
LTT=length(TT);
M=length(jump);
point=zeros(M,1);
point(1)=0;
for j=2:M
    point(j)=randn;
end
K=zeros(M,1);
K(1)=0;
K(2)=1;
for j=3:M
    K(j)=1;
end
I=zeros(LTT,1);
I(1)=0;
for i=2:LTT
    for j=1:M
        if TT(i)==jump(j)
            I(i)=K(j)* zita;
        end
    end
end


Aref=zeros(NN,NN);

Aref(1,2)=1e-4;  Aref(1,6)=1e-4;

Aref(2,6)=2e-4;  Aref(2,7)=2e-4;
Aref(3,1)=2e-4;  Aref(3,2)=2e-4;  Aref(3,8)=2e-4;
Aref(4,1)=2e-4;  Aref(4,3)=2e-4;  Aref(4,9)=2e-4;
Aref(5,1)=2e-4;  Aref(5,4)=2e-4;  Aref(5,10)=2e-4;
Aref(6,5)=2e-4;  Aref(6,11)=2e-4;

Aref(7,6)=6.3e-4;   Aref(7,16)=6.3e-4;
Aref(8,2)=6.3e-4;   Aref(8,12)=6.3e-4;
Aref(9,3)=6.3e-4;   Aref(9,13)=6.3e-4;
Aref(10,4)=6.3e-4;  Aref(10,14)=6.3e-4;
Aref(11,5)=6.3e-4;  Aref(11,15)=6.3e-4;

Aref(12,7)=5.3e-4;  Aref(12,13)=5.3e-4;
Aref(13,8)=5.3e-4;  Aref(13,14)=5.3e-4;  Aref(13,18)=5.3e-4;
Aref(14,9)=5.3e-4;  Aref(14,15)=5.3e-4;  Aref(14,19)=5.3e-4;
Aref(15,10)=5.3e-4; Aref(15,16)=5.3e-4;  Aref(15,20)=5.3e-4;
Aref(16,11)=5.3e-4; Aref(16,12)=5.3e-4;  Aref(16,17)=5.3e-4;

Aref(17,13)=5e-4; Aref(17,20)=5e-4;
Aref(18,14)=5e-4; Aref(18,17)=5e-4;
Aref(19,15)=5e-4; Aref(19,18)=5e-4;
Aref(20,16)=5e-4; Aref(20,19)=5e-4;

Adj=(Aref>0);
Reach=eye(NN)>0;
for kk=1:NN
    Reach=Reach|((double(Reach)*double(Adj))>0);
end
assert(all(Reach(:)),'Reference-2 digraph is not strongly connected.');


couplingUnit=8e-4;
A=Aref/couplingUnit;


fuzzy_rule_number=1;
eta_fuzzy=1;

mu=0.1;

a_i=[0.0301 0.0302 0.0303 0.0304 0.0305 0.0306 0.0307 0.0308 0.0309 0.03 0.03 0.03 0.03 0.03 0.03 0.03 0.03 0.03 0.03 0.03]';

c_i_ref=[12.8001 12.8002 12.8003 12.8004 12.8005 12.8006 12.8007 0.6008 0.6009 12.8 12.8 12.8 12.8 12.8 12.8 12.8 12.8 12.8 12.8 12.8]';


c_i=[0.6050 0.6068 0.6086 0.6104 0.6121 0.6139 0.6007 0.6008 0.6009 0.6010 0.6011 0.6157 0.6175 0.6193 0.6211 0.6229 0.6246 0.6264 0.6282 0.6300]';

phi_i=0.014*ones(NN,1);

a0=0.03;
c0=0.6;
phi0=0.015;


cd_mode=[0.0005 0.0006];

rho_mode=[0.0020 0.0025];

sigmaTau_mode=[0.0002 0.0003];

ell1_mode=[0.0003 0.0004];
ell2_mode=[0.00010 0.00015];

input_bias=linspace(-1.0e-5,1.0e-5,NN)';

tauBar=0.0001;

pinning_set=[1 2 3 4 5 6 12 13 14 15 16 17 18 19 20];

pin_mask=false(NN,1);
pin_mask(pinning_set)=true;

assert(sum(pin_mask)==15,'Exactly 15 nodes must be pinned.');

directCover=true(NN,1);
for ii=1:NN
    if ~pin_mask(ii)
        directCover(ii)=any(A(ii,pinning_set)>0);
    end
end
if all(directCover(~pin_mask))
    fprintf('Pinning diagnostic: every unpinned node has at least one pinned predecessor.\n');
else
    fprintf('Pinning diagnostic: some unpinned nodes have no directly pinned predecessor; strong connectivity is still checked separately.\n');
    fprintf('Nodes without direct pinned predecessor: ');
    fprintf('%d ',find(~pin_mask & ~directCover));
    fprintf('\n');
end

dGain=36;
dVec=zeros(NN,1);
dVec(pin_mask)=dGain;

lambda2=max(dVec);



control_state=zeros(NN,N);
intervalStartIdxNode=ones(NN,N,'uint32');
T1_node=cell(NN,1);
kesa1_node=cell(NN,1);


node=pinning_set(1);
control_state(node,:)=jxkz;
T1_node{node}=T1;
kesa1_node{node}=kesa1;

for kk=2:length(T1)
    sidx=max(1,round(T1(kk-1)/step)+1);
    eidx=min(N,round(T1(kk)/step)+1);

    if sidx<=eidx
        intervalStartIdxNode(node,sidx:eidx)=uint32(sidx);
    end
end


for rr=2:length(pinning_set)

    node=pinning_set(rr);

    Tnode=0;
    jnode=1;

    while(Tnode(jnode)<tmax)
        Tnode(jnode+1)=Tnode(jnode)+unifrnd(0.35,0.50);
        Tnode(jnode+1)=ceil(Tnode(jnode+1)/step)*step;
        jnode=jnode+1;
    end

    Tnode(jnode)=tmax;

    kesanode=zeros(length(Tnode)-1,1);

    for kk=1:length(Tnode)-1
        kesanode(kk)=unifrnd(kesa/1.1,kesa);
        kesanode(kk)=ceil(kesanode(kk)/step)*step;
    end

    jnode_state=zeros(1,N);

    for kk=2:length(Tnode)

        s0=1+ceil(Tnode(kk-1)/step);
        activeEnd=ceil(Tnode(kk-1)/step)+ceil((1-kesanode(kk-1))*(ceil(Tnode(kk)/step)-ceil(Tnode(kk-1)/step)));
        e0=min(N,ceil(Tnode(kk)/step));

        if s0<=min(N,activeEnd)
            jnode_state(s0:min(N,activeEnd))=1;
        end

        if max(1,activeEnd)<=e0
            jnode_state(max(1,activeEnd):e0)=0;
        end

        sidx=max(1,round(Tnode(kk-1)/step)+1);
        eidx=min(N,round(Tnode(kk)/step)+1);

        if sidx<=eidx
            intervalStartIdxNode(node,sidx:eidx)=uint32(sidx);
        end
    end

    control_state(node,:)=jnode_state;
    T1_node{node}=Tnode;
    kesa1_node{node}=kesanode;
end

for node=1:NN

    if ~pin_mask(node)
        control_state(node,:)=0;
    end
end

dminStepNode=zeros(NN,1);
dmaxStepNode=zeros(NN,1);
dminNode=zeros(NN,1);
dmaxNode=zeros(NN,1);

for rr=1:length(pinning_set)

    node=pinning_set(rr);

    dminStepNode(node)=6+mod(rr-1,3);
    dmaxStepNode(node)=11+mod(rr-1,3);

    dminNode(node)=dminStepNode(node)*step;
    dmaxNode(node)=dmaxStepNode(node)*step;
end

assert(all(tauBar<dminNode(pinning_set)),'Assumption 2 fails: tauBar must be smaller than every dmin_i.');

sampling_points=false(NN,N);
latestSampleIdxNode=ones(NN,N,'uint32');
sampleGapList=cell(NN,1);

for node=pinning_set

    stateNode=control_state(node,:);

    onStart=find(diff([0 stateNode])==1);
    onEnd=find(diff([stateNode 0])==-1);

    gapRecord=[];

    for seg=1:min(length(onStart),length(onEnd))

        startIdx=onStart(seg);
        endBoundary=min(N,onEnd(seg)+1);

        totalSteps=endBoundary-startIdx;

        if totalSteps<=0
            continue;
        end

        dminSteps=dminStepNode(node);
        dmaxSteps=dmaxStepNode(node);

        mMin=ceil(totalSteps/dmaxSteps);
        mMax=floor(totalSteps/dminSteps);

        assert(mMin<=mMax,'Cannot partition one control interval within the selected dmin_i/dmax_i bounds.');

        mNumber=randi([mMin,mMax]);

        gaps=dminSteps*ones(1,mNumber);
        remainingSteps=totalSteps-sum(gaps);

        while remainingSteps>0

            candidates=find(gaps<dmaxSteps);

            assert(~isempty(candidates),'Sampling-gap construction failed.');

            pick=candidates(randi(length(candidates)));
            gaps(pick)=gaps(pick)+1;
            remainingSteps=remainingSteps-1;
        end

        sampleIndices=startIdx+[0 cumsum(gaps)];

        for kk=1:mNumber

            leftIdx=sampleIndices(kk);
            rightIdx=sampleIndices(kk+1)-1;

            sampling_points(node,leftIdx)=true;
            latestSampleIdxNode(node,leftIdx:rightIdx)=uint32(leftIdx);
        end

        if sampleIndices(end)<=N
            sampling_points(node,sampleIndices(end))=true;
        end

        gapRecord=[gapRecord gaps*step];
    end

    sampleGapList{node}=gapRecord;
end

fprintf('\n==============================================================\n');
fprintf('APAIDSOC nonuniform sampling check\n');
fprintf('==============================================================\n');

actualDminNode=zeros(NN,1);
actualDmaxNode=zeros(NN,1);

for rr=1:length(pinning_set)

    node=pinning_set(rr);
    gaps=sampleGapList{node};

    assert(~isempty(gaps),'No APAIDSOC sampling gaps were generated for one pinned node.');

    actualDminNode(node)=min(gaps);
    actualDmaxNode(node)=max(gaps);

    assert(actualDminNode(node)>=dminNode(node)-1e-12,'Generated sampling interval is smaller than dmin_i.');
    assert(actualDmaxNode(node)<=dmaxNode(node)+1e-12,'Generated sampling interval is larger than dmax_i.');

    fprintf('node %2d: design=[%.4f, %.4f] ms, actual=[%.4f, %.4f] ms\n',node,1000*dminNode(node),1000*dmaxNode(node),1000*actualDminNode(node),1000*actualDmaxNode(node));
end

dminGlobal=min(dminNode(pinning_set));
dmaxGlobal=max(dmaxNode(pinning_set));
tildeTau=max(tauBar,tauBar+dmaxGlobal);

fprintf('global dmin = %.8f s\n',dminGlobal);
fprintf('global dmax = %.8f s\n',dmaxGlobal);
fprintf('tauBar      = %.8f s\n',tauBar);
fprintf('tildeTau    = %.8f s\n',tildeTau);
fprintf('==============================================================\n');

assert(tauBar<dminGlobal,'Assumption 2 fails: tauBar must be smaller than global dmin.');




alpha1_i_eps=zeros(NN,2);
alpha2_i_eps=zeros(NN,2);
beta1_i_eps=zeros(NN,2);
beta2_i_eps=zeros(NN,2);
L1_i_eps=zeros(NN,2);
L2_i_eps=zeros(NN,2);

for epsMode=1:2
    for node=1:NN
        J0=[-mu, 1;
            -(mu-a_i(node))*mu-c_i(node), mu-a_i(node)];

        J1=[-mu, 1;
                        -(mu-a_i(node))*mu-c_i(node)+rho_mode(epsMode), mu-a_i(node)];

        alpha1_i_eps(node,epsMode)=max(norm(J0,2),norm(J1,2));

        alpha2_i_eps(node,epsMode)=abs(cd_mode(epsMode));

        beta1_i_eps(node,epsMode)=abs(phi_i(node));
        beta2_i_eps(node,epsMode)=abs(sigmaTau_mode(epsMode));

        L1_i_eps(node,epsMode)=abs(ell1_mode(epsMode));
        L2_i_eps(node,epsMode)=abs(ell2_mode(epsMode));
    end
end

Gamma_ij=zeros(NN,NN);
Gamma_ij(A>0)=1;
Gamma=max(Gamma_ij(:));

rho1=max(abs(input_bias));

alpha1=max(alpha1_i_eps(:));
alpha2=max(alpha2_i_eps(:));
beta1=max(beta1_i_eps(:));
beta2=max(beta2_i_eps(:));
L1=max(L1_i_eps(:));
L2=max(L2_i_eps(:));

Q_bound=0.15;
V_bound=0.12; 

q1_f=zeros(NN,1);
q1_g=zeros(NN,1);
q1_levy=zeros(NN,1);

for node=1:NN
   
        q1_f(node)=abs(a_i(node)-a0)*(V_bound+mu*Q_bound) +abs(c_i(node)-c0)*Q_bound;

    q1_g(node)=abs(phi_i(node)-phi0)*Q_bound;

    q1_levy(node)=0;
end

q1=max([q1_f; q1_g; q1_levy]);
q1=max(q1,1e-12);

fprintf('\n==============================================================\n');
fprintf('Complete Assumption-1 constants\n');
fprintf('==============================================================\n');
fprintf('c_i range                   = %.6f to %.6f\n',min(c_i),max(c_i));
fprintf('reference-2 c_i range       = %.6f to %.6f\n',min(c_i_ref),max(c_i_ref));
fprintf('alpha1 = %.10f\n',alpha1);
fprintf('alpha2 = %.10f\n',alpha2);
fprintf('beta1  = %.10f\n',beta1);
fprintf('beta2  = %.10f\n',beta2);
fprintf('L1     = %.10f\n',L1);
fprintf('L2     = %.10f\n',L2);
fprintf('rho1   = %.10f\n',rho1);
fprintf('Gamma  = %.10f\n',Gamma);
fprintf('q1     = %.10f  (on |q0|<=%.2f, |qtilde0|<=%.2f)\n', q1,Q_bound,V_bound);

fprintf('\nPer-mode maxima:\n');
for epsMode=1:2
        fprintf(['mode %d: alpha1_eps=%.10f, alpha2_eps=%.10f, ' 'beta1_eps=%.10f, beta2_eps=%.10f, ' 'L1_eps=%.10f, L2_eps=%.10f\n'], epsMode, max(alpha1_i_eps(:,epsMode)), max(alpha2_i_eps(:,epsMode)), max(beta1_i_eps(:,epsMode)), max(beta2_i_eps(:,epsMode)), max(L1_i_eps(:,epsMode)), max(L2_i_eps(:,epsMode)));
end


Bgraph=zeros(NN,NN);
for ii=1:NN
    for jj2=1:NN
        if A(ii,jj2)>0
                        Bgraph(ii,jj2)=max((A(ii,jj2)^2)*(Gamma_ij(ii,jj2)^2), A(ii,jj2)*Gamma_ij(ii,jj2));
        end
    end
end

p_i=sum(Bgraph,2);
pGraph=max(p_i);

LaplacianB=diag(sum(Bgraph,2))-Bgraph;

eigPin=eig(LaplacianB+diag(dVec));
fprintf('min eig(L+B)=%.10f\n',min(real(eigPin)));

[Vgraph,Dgraph]=eig(LaplacianB.');
[~,zeroIdx]=min(abs(diag(Dgraph)));
cGraph=real(Vgraph(:,zeroIdx));

if sum(cGraph)<0
    cGraph=-cGraph;
end

cGraph=abs(cGraph);
cGraph=cGraph/max(cGraph);

assert(all(cGraph>0),'Cofactor vector must be positive for a strongly connected digraph.');

theta=0.65;
omega0=0.00;
betaTimer=0.05;

simEndIdx=min(N,round(tmax/step)+1);
timeGrid=(0:simEndIdx-1)'*step;

actualDutyNode=zeros(NN,1);
omega0_required_node=zeros(NN,1);

for node=pinning_set

    controlCum=[0;cumsum(double(control_state(node,1:simEndIdx-1)))'*step];

    Dtheta=theta*timeGrid-controlCum;
    prefixMin=cummin(Dtheta);

    omega0_required_node(node)=max(Dtheta-prefixMin);
    actualDutyNode(node)=sum(control_state(node,1:simEndIdx-1))*step/tmax;
end

actualDuty=min(actualDutyNode(pinning_set));
omega0_required=max(omega0_required_node(pinning_set));

omega0=max(0.05,omega0_required+0.03);

fprintf('\n==============================================================\n');
fprintf('Definition 2 / APAIDSOC asynchronous activation check\n');
fprintf('==============================================================\n');

for rr=1:length(pinning_set)

    node=pinning_set(rr);

    fprintf('node %2d: duty=%.8f, omega0_required=%.8f\n',node,actualDutyNode(node),omega0_required_node(node));
end

fprintf('minimum duty         = %.8f\n',actualDuty);
fprintf('theta                = %.8f\n',theta);
fprintf('max omega0_required  = %.8f\n',omega0_required);
fprintf('omega0_selected      = %.8f\n',omega0);
fprintf('tauBar               = %.8f\n',tauBar);
fprintf('global dmin          = %.8f\n',dminGlobal);
fprintf('global dmax          = %.8f\n',dmaxGlobal);
fprintf('tildeTau             = %.8f\n',tildeTau);

assert(all(actualDutyNode(pinning_set)>theta),'At least one pinned node violates the average control-rate choice theta.');
assert(omega0>=omega0_required,'Definition 2 fails: increase omega0.');
assert(tauBar<dminGlobal,'Assumption 2 fails: tauBar must be smaller than dmin.');

gammaBar=1/0.5;
rbar=1;
qWeight=ones(NN,2);

delta1=0.05;
delta3=3.00;
eps2=2.00;

rhoBar4=24*tildeTau*alpha1^2+12*beta1^2+12*tildeTau*L1^2*gammaBar;
rhoBar5=12*tildeTau*lambda2^2;
rhoBar6=48*tildeTau*NN*pGraph+24*tildeTau*alpha2^2+12*beta2^2+12*tildeTau*L2^2*gammaBar;

R3=tildeTau*(rhoBar4+rhoBar5+rhoBar6);
R4=24*tildeTau*(q1^2+rho1^2)+6*q1^2+6*q1^2*gammaBar;

topology_i=zeros(NN,1);

for ii=1:NN
    topology_i(ii)=sum(A(ii,:).*Gamma_ij(ii,:));
end

transitionTerm=zeros(NN,2);

localBase_2=zeros(NN,2);
localLambda1_2=zeros(NN,2);
localLambda3_2=zeros(NN,2);

for epsMode=1:2

    for node=1:NN

        localBase_2(node,epsMode)=2*alpha1_i_eps(node,epsMode)+2*delta1+eps2+sqrt(rbar)*topology_i(node)+2*delta3+4*beta1_i_eps(node,epsMode)^2+4*L1_i_eps(node,epsMode)^2*gammaBar+betaTimer*(1-theta)+transitionTerm(node,epsMode);

        localLambda1_2(node,epsMode)=2*dVec(node)-localBase_2(node,epsMode);
        localLambda3_2(node,epsMode)=localBase_2(node,epsMode);
    end
end

Lambda1_2=max(localLambda1_2(:));
Lambda3_2=max(localLambda3_2(:));
dbar=max(dVec);

Lambda2_each_2=zeros(NN,2);

for epsMode=1:2

    for node=1:NN

        multiplier=exp(betaTimer*omega0)*qWeight(node,epsMode)*cGraph(node);

        Lambda2_each_2(node,epsMode)=multiplier*(dbar^2*R3/(2*delta3)+2*alpha2_i_eps(node,epsMode)^2/(delta1^2)+4*gammaBar-4*beta2_i_eps(node,epsMode)^2-4*L2_i_eps(node,epsMode)^2);
    end
end

Lambda2_2=max(Lambda2_each_2(:));

etaCommon_2=NN/eps2*(2*q1^2+2*rho1^2+NN*q1^2+NN*rbar*q1^2)+dbar^2/(2*delta3)*tildeTau*sum(cGraph)*R4;

eta_each_2=zeros(NN,2);

for epsMode=1:2

    for node=1:NN
        eta_each_2(node,epsMode)=exp(betaTimer*omega0)*qWeight(node,epsMode)*cGraph(node)*etaCommon_2;
    end
end

eta_2=max(eta_each_2(:));

lambda_cond_2=Lambda1_2*theta-Lambda2_2*exp(2*(Lambda1_2-Lambda2_2)*tildeTau)-Lambda3_2*(1-theta);

btilde_2=(Lambda1_2+Lambda3_2)*omega0;

PsiLower=min(cGraph);
PsiUpper=max(exp(betaTimer*omega0)*cGraph);

theoryUltimateBound_2=eta_2*exp(btilde_2)/(PsiLower*lambda_cond_2);

baseConservative_2=2*alpha1+2*delta1+eps2+sqrt(rbar)*max(topology_i)+2*delta3+4*beta1^2+4*L1^2*gammaBar+betaTimer*(1-theta);

Lambda1_conservative_2=2*dGain-baseConservative_2;
Lambda3_conservative_2=baseConservative_2;

Lambda2_conservative_2=exp(betaTimer*omega0)*(dbar^2*R3/(2*delta3)+2*alpha2^2/(delta1^2)+4*gammaBar-4*beta2^2-4*L2^2);

lambda_cond_conservative_2=Lambda1_conservative_2*theta-Lambda2_conservative_2*exp(2*(Lambda1_conservative_2-Lambda2_conservative_2)*tildeTau)-Lambda3_conservative_2*(1-theta);

fprintf('\n==============================================================\n');
fprintf('Theorem 3.2 complete numerical check for APAIDSOC\n');
fprintf('==============================================================\n');
fprintf('pGraph                      = %.10f\n',pGraph);
fprintf('rhoBar4                     = %.10f\n',rhoBar4);
fprintf('rhoBar5                     = %.10f\n',rhoBar5);
fprintf('rhoBar6                     = %.10f\n',rhoBar6);
fprintf('R3                           = %.10f\n',R3);
fprintf('R4                           = %.10f\n',R4);
fprintf('Lambda1_2                    = %.10f\n',Lambda1_2);
fprintf('Lambda2_2                    = %.10f\n',Lambda2_2);
fprintf('Lambda3_2                    = %.10f\n',Lambda3_2);
fprintf('Lambda1_2-Lambda2_2          = %.10f  (must > 0)\n',Lambda1_2-Lambda2_2);
fprintf('eta_2                        = %.10e\n',eta_2);
fprintf('theory ultimate bound APAIDSOC = %.10e\n',theoryUltimateBound_2);
fprintf('lambda_cond_2                = %.10f  (must > 0)\n',lambda_cond_2);
fprintf('lambda_cond_2 global-max     = %.10f  (must > 0)\n',lambda_cond_conservative_2);
fprintf('global-max L1_2-L2_2         = %.10f  (must > 0)\n',Lambda1_conservative_2-Lambda2_conservative_2);
fprintf('A_min, A_max                 = %.6f, %.6f\n',min(A(A>0)),max(A(A>0)));
fprintf('couplingUnit                 = %.6e\n',couplingUnit);
fprintf('dGain                        = %.6f\n',dGain);
fprintf('global dmin                  = %.8f\n',dminGlobal);
fprintf('global dmax                  = %.8f\n',dmaxGlobal);
fprintf('tildeTau                     = %.8f\n',tildeTau);
fprintf('theta                        = %.6f\n',theta);
fprintf('omega0                       = %.6f\n',omega0);
fprintf('delta1, delta3               = %.6f, %.6f\n',delta1,delta3);
fprintf('step                         = %.8f\n',step);
fprintf('Pinned nodes (15)            = ');
fprintf('%d ',pinning_set);
fprintf('\nUnpinned nodes (5)           = ');
fprintf('%d ',find(~pin_mask));
fprintf('\n==============================================================\n\n');

assert(Lambda1_2>0 && Lambda2_2>0 && Lambda3_2>0,'Theorem 3.2 Lambda constants must be positive.');
assert(Lambda1_2>Lambda2_2,'Theorem 2.1 initial-history condition requires Lambda1_2 > Lambda2_2.');
assert(lambda_cond_2>0,'Theorem 3.2 lambda_cond_2 must be positive.');
assert(Lambda1_conservative_2>Lambda2_conservative_2,'Global-max APAIDSOC check requires Lambda1_conservative_2 > Lambda2_conservative_2.');
assert(lambda_cond_conservative_2>0,'Global-max auxiliary APAIDSOC parameter check fails.');

X1=zeros(NN,N);       % APAIDSOC followers q_i
X2=zeros(NN,N);       % APAIDSOC followers qtilde_i

X1_no=zeros(NN,N);    % without control
X2_no=zeros(NN,N);

Y1=zeros(1,N);        % leader q_0
Y2=zeros(1,N);        % leader qtilde_0

U1=zeros(NN,N);
U2=zeros(NN,N);
Y1(1:NN)=-0.05;
Y2(1:NN)=0.08;

for node=1:NN
    x10=-0.05+0.08*sin(2*pi*node/NN);
    x20= 0.08+0.06*cos(2*pi*node/NN);

    X1(node,1:NN)=x10;
    X2(node,1:NN)=x20;

    X1_no(node,1:NN)=x10;
    X2_no(node,1:NN)=x20;
end

for i=NN:simEndIdx-1

    current_time=(i-1)*step;

    tau_now=0.5*tauBar*(1+sin(0.7*current_time));
    tau_steps=round(tau_now/step);
    delay_idx=max(1,i-tau_steps);

    for j33=1:NN

        if pin_mask(j33) && control_state(j33,i)==1

            sampleIdx=double(latestSampleIdxNode(j33,i));

            assert(sampleIdx>=1 && sampleIdx<=i,'APAIDSOC latest sample index is invalid.');

            delayed_sample_idx=max(1,sampleIdx-tau_steps);

            e1_delayed=X1(j33,delayed_sample_idx)-Y1(delayed_sample_idx);
            e2_delayed=X2(j33,delayed_sample_idx)-Y2(delayed_sample_idx);

            U1(j33,i)=-dVec(j33)*e1_delayed;
            U2(j33,i)=-dVec(j33)*e2_delayed;
        else
            U1(j33,i)=0;
            U2(j33,i)=0;
        end
    end

    dB=sqrt(step)*randn;

    I0=2e-4*sin(0.5*current_time);
    if(yy(min(i,length(yy)))==1)
        for j=1:NN

            coupling1=A(j,:)*sin(X1(:,delay_idx)-X1(j,delay_idx));
            coupling2=A(j,:)*sin(X2(:,delay_idx)-X2(j,delay_idx));
            Ii=I0+input_bias(j);

                        X1(j,i+1)=X1(j,i)+step*( X2(j,i)-mu*X1(j,i) +coupling1 +U1(j,i));

                        X2(j,i+1)=X2(j,i)+step*( (mu-a_i(j))*(X2(j,i)-mu*X1(j,i)) -c_i(j)*X1(j,i) -cd_mode(1)*X1(j,delay_idx) +rho_mode(1)*tanh(X1(j,i)) +Ii +coupling2 +U2(j,i)) +(phi_i(j)*X1(j,i)+sigmaTau_mode(1)*X1(j,delay_idx))*dB +ell1_mode(1)*I(i)*X1(j,i) +ell2_mode(1)*I(i)*X1(j,delay_idx);
            coupling1_no=A(j,:)*sin(X1_no(:,delay_idx)-X1_no(j,delay_idx));
            coupling2_no=A(j,:)*sin(X2_no(:,delay_idx)-X2_no(j,delay_idx));

                        X1_no(j,i+1)=X1_no(j,i)+step*( X2_no(j,i)-mu*X1_no(j,i) +coupling1_no);

                        X2_no(j,i+1)=X2_no(j,i)+step*( (mu-a_i(j))*(X2_no(j,i)-mu*X1_no(j,i)) -c_i(j)*X1_no(j,i) -cd_mode(1)*X1_no(j,delay_idx) +rho_mode(1)*tanh(X1_no(j,i)) +Ii +coupling2_no) +(phi_i(j)*X1_no(j,i)+sigmaTau_mode(1)*X1_no(j,delay_idx))*dB +ell1_mode(1)*I(i)*X1_no(j,i) +ell2_mode(1)*I(i)*X1_no(j,delay_idx);

            if j==1
                                Y1(i+1)=Y1(i)+step*( Y2(i)-mu*Y1(i));

                                Y2(i+1)=Y2(i)+step*( (mu-a0)*(Y2(i)-mu*Y1(i)) -c0*Y1(i) -cd_mode(1)*Y1(delay_idx) +rho_mode(1)*tanh(Y1(i)) +I0) +(phi0*Y1(i)+sigmaTau_mode(1)*Y1(delay_idx))*dB +ell1_mode(1)*I(i)*Y1(i) +ell2_mode(1)*I(i)*Y1(delay_idx);
            end
        end

    elseif(yy(min(i,length(yy)))==2)
        for j=1:NN
            coupling1=A(j,:)*sin(X1(:,delay_idx)-X1(j,delay_idx));
            coupling2=A(j,:)*sin(X2(:,delay_idx)-X2(j,delay_idx));
            Ii=I0+input_bias(j);

                        X1(j,i+1)=X1(j,i)+step*( X2(j,i)-mu*X1(j,i) +coupling1 +U1(j,i));

                        X2(j,i+1)=X2(j,i)+step*( (mu-a_i(j))*(X2(j,i)-mu*X1(j,i)) -c_i(j)*X1(j,i) -cd_mode(2)*X1(j,delay_idx) +rho_mode(2)*tanh(X1(j,i)) +Ii +coupling2 +U2(j,i)) +(phi_i(j)*X1(j,i)+sigmaTau_mode(2)*X1(j,delay_idx))*dB +ell1_mode(2)*I(i)*X1(j,i) +ell2_mode(2)*I(i)*X1(j,delay_idx);
            coupling1_no=A(j,:)*sin(X1_no(:,delay_idx)-X1_no(j,delay_idx));
            coupling2_no=A(j,:)*sin(X2_no(:,delay_idx)-X2_no(j,delay_idx));

                        X1_no(j,i+1)=X1_no(j,i)+step*( X2_no(j,i)-mu*X1_no(j,i) +coupling1_no);

                        X2_no(j,i+1)=X2_no(j,i)+step*( (mu-a_i(j))*(X2_no(j,i)-mu*X1_no(j,i)) -c_i(j)*X1_no(j,i) -cd_mode(2)*X1_no(j,delay_idx) +rho_mode(2)*tanh(X1_no(j,i)) +Ii +coupling2_no) +(phi_i(j)*X1_no(j,i)+sigmaTau_mode(2)*X1_no(j,delay_idx))*dB +ell1_mode(2)*I(i)*X1_no(j,i) +ell2_mode(2)*I(i)*X1_no(j,delay_idx);
            if j==1
                                Y1(i+1)=Y1(i)+step*( Y2(i)-mu*Y1(i));

                                Y2(i+1)=Y2(i)+step*( (mu-a0)*(Y2(i)-mu*Y1(i)) -c0*Y1(i) -cd_mode(2)*Y1(delay_idx) +rho_mode(2)*tanh(Y1(i)) +I0) +(phi0*Y1(i)+sigmaTau_mode(2)*Y1(delay_idx))*dB +ell1_mode(2)*I(i)*Y1(i) +ell2_mode(2)*I(i)*Y1(delay_idx);
            end
        end
    end

end
if simEndIdx<N
    nTail=N-simEndIdx;

    X1(:,simEndIdx+1:N)=repmat(X1(:,simEndIdx),1,nTail);
    X2(:,simEndIdx+1:N)=repmat(X2(:,simEndIdx),1,nTail);

    X1_no(:,simEndIdx+1:N)=repmat(X1_no(:,simEndIdx),1,nTail);
    X2_no(:,simEndIdx+1:N)=repmat(X2_no(:,simEndIdx),1,nTail);

    Y1(simEndIdx+1:N)=repmat(Y1(simEndIdx),1,nTail);
    Y2(simEndIdx+1:N)=repmat(Y2(simEndIdx),1,nTail);
end

maxLeaderQ=max(abs(Y1(1:simEndIdx)));
maxLeaderV=max(abs(Y2(1:simEndIdx)));

fprintf('max |q0(t)|       = %.8f, assumed Q_bound = %.8f\n',maxLeaderQ,Q_bound);
fprintf('max |qtilde0(t)|  = %.8f, assumed V_bound = %.8f\n',maxLeaderV,V_bound);

if maxLeaderQ>Q_bound || maxLeaderV>V_bound
        warning(['Leader left the q1 working box. Increase Q_bound/V_bound and ' 'recompute q1 before using the numerical theorem bound.']);
end

tt=(0:N-1)*step;

E1=X1-Y1;
E2=X2-Y2;

E1_no=X1_no-Y1;
E2_no=X2_no-Y2;

ErrEnergy=sum(E1.^2+E2.^2,1);
ErrEnergyNo=sum(E1_no.^2+E2_no.^2,1);

tt=(0:N-1)*step;

plotTshort=min(2,tmax);
plotIdxShort=(tt<=plotTshort);

plotTmain=min(10,tmax);
plotIdxMain=(tt<=plotTmain);

figure(1);
clf;
set(gcf,'Color','w','Name','Fig. 1. Asynchronous intermittent control');

ax=axes;
hold(ax,'on');

show_nodes=pinning_set(1:3);

for rr=1:length(show_nodes)
    node=show_nodes(rr);
    stateNode=double(control_state(node,plotIdxShort));
    tShort=tt(plotIdxShort);

    onStart=find(diff([0 stateNode])==1);
    onEnd=find(diff([stateNode 0])==-1);

    for kk=1:min(length(onStart),length(onEnd))
        x1=tShort(onStart(kk));
        x2=tShort(onEnd(kk));
        plot(ax,[x1 x2],[rr rr],'LineWidth',2.2);
    end

    sampleMaskNode=sampling_points(node,plotIdxShort);

    plot(ax,tShort(sampleMaskNode),rr*ones(1,sum(sampleMaskNode)),'k.','MarkerSize',5);
end

xlabel(ax,'t, 0 \leq t \leq 2','Interpreter','tex');
ylabel(ax,'Control state','Interpreter','none');

xlim(ax,[0 plotTshort]);
ylim(ax,[0.5 3.5]);
yticks(ax,[1 2 3]);
yticklabels(ax,{sprintf('Node %d',show_nodes(1)),sprintf('Node %d',show_nodes(2)),sprintf('Node %d',show_nodes(3))});

grid(ax,'on');
box(ax,'on');

figure(2);
clf;
set(gcf,'Color','w','Name','Fig. 2. Controller trajectories');

ax=axes;
hold(ax,'on');

for node=pinning_set
    plot(ax,tt(plotIdxShort),U1(node,plotIdxShort),'LineWidth',0.75);
    plot(ax,tt(plotIdxShort),U2(node,plotIdxShort),'LineWidth',0.75);
end

plot(ax,[0 plotTshort],[0 0],'k--','LineWidth',0.65);

xlabel(ax,'t, 0 \leq t \leq 2','Interpreter','tex');
ylabel(ax,'$u_{i}(t)$, pinned nodes','Interpreter','latex');
%title(ax,'APAIDSOC Controller trajectories','Interpreter','none');

xlim(ax,[0 plotTshort]);
box(ax,'on');
figure(3);
clf;
set(gcf,'Color','w','Name','Fig. 3. Follower network');

ax=axes;
hold(ax,'on');

for node=1:NN
    plot(ax,tt(plotIdxMain),X1_no(node,plotIdxMain),'LineWidth',0.65);
    plot(ax,tt(plotIdxMain),X2_no(node,plotIdxMain),'LineWidth',0.65);
end

xlabel(ax,'t, 0 \leq t \leq 10','Interpreter','tex');
ylabel(ax,'$x_{i}(t), i=1-20$','Interpreter','latex');
%title(ax,'Follower network','Interpreter','none');

xlim(ax,[0 plotTmain]);
box(ax,'on');

figure(4);
clf;
set(gcf,'Color','w','Name','Fig. 4. Leader system');

ax=axes;
plot(ax,tt(plotIdxMain),Y1(plotIdxMain),'b','LineWidth',1.2);
hold(ax,'on');
plot(ax,tt(plotIdxMain),Y2(plotIdxMain),'b','LineWidth',1.2);

xlabel(ax,'t, 0 \leq t \leq 10','Interpreter','tex');
ylabel(ax,'$y(t)$','Interpreter','latex');

xlim(ax,[0 plotTmain]);
box(ax,'on');

figure(5);
clf;
set(gcf,'Color','w','Name','Fig. 5. Synchronization error');

ax=axes;
hold(ax,'on');

for node=1:NN
    plot(ax,tt(plotIdxMain),E1(node,plotIdxMain),'LineWidth',0.65);
    plot(ax,tt(plotIdxMain),E2(node,plotIdxMain),'LineWidth',0.65);
end

plot(ax,[0 plotTmain],[0 0],'k--','LineWidth',0.65);

xlabel(ax,'t, 0 \leq t \leq 10','Interpreter','tex');
ylabel(ax,'$E_{i}(t), i=1-20$','Interpreter','latex');

xlim(ax,[0 plotTmain]);
box(ax,'on');

figure(6);
clf;
set(gcf,'Color','w','Name','Fig. 6. Error system without control');

ax=axes;
hold(ax,'on');

for node=1:NN
    plot(ax,tt(plotIdxMain),E1_no(node,plotIdxMain),'LineWidth',0.65);
    plot(ax,tt(plotIdxMain),E2_no(node,plotIdxMain),'LineWidth',0.65);
end

plot(ax,[0 plotTmain],[0 0],'k--','LineWidth',0.65);

xlabel(ax,'t, 0 \leq t \leq 10','Interpreter','tex');
ylabel(ax,'$E_{i}(t), i=1-20$','Interpreter','latex');

xlim(ax,[0 plotTmain]);
box(ax,'on');

diagStart=1.5;
diagIdx=(tt>=diagStart & tt<=tmax);
pointErrorNorm=sqrt(E1(:,diagIdx).^2+E2(:,diagIdx).^2);
singlePathMaxError=max(max(pointErrorNorm));
singlePathMeanError=mean(mean(pointErrorNorm));
singlePathMeanEnergy=mean(ErrEnergy(diagIdx));
pinnedErrorNorm=sqrt(E1(pin_mask,diagIdx).^2+E2(pin_mask,diagIdx).^2);
unpinnedErrorNorm=sqrt(E1(~pin_mask,diagIdx).^2+E2(~pin_mask,diagIdx).^2);
pinnedMaxError=max(pinnedErrorNorm(:));
unpinnedMaxError=max(unpinnedErrorNorm(:));
fprintf('\nSingle-path diagnostic on [%.2f, %.2f] s:\n',diagStart,tmax);
fprintf('max node error norm       = %.6e\n',singlePathMaxError);
fprintf('mean node error norm      = %.6e\n',singlePathMeanError);
fprintf('mean total error energy   = %.6e\n',singlePathMeanEnergy);
fprintf('max pinned-node error     = %.6e\n',pinnedMaxError);
fprintf('max unpinned-node error   = %.6e\n',unpinnedMaxError);
allNodeFinalMax=max(sqrt(E1(:,simEndIdx).^2+E2(:,simEndIdx).^2));
fprintf('max final all-node error   = %.6e\n',allNodeFinalMax);
fprintf('These are sample-path values, not the mean-square theorem criterion.\n');

tailStart=max(1,simEndIdx-round(1/step));
fprintf('\n==============================================================\n');
fprintf('Simulation completed.\n');
fprintf('Final error energy without control       = %.6e\n',ErrEnergyNo(simEndIdx));
fprintf('Final error energy under APAIDSOC         = %.6e\n',ErrEnergy(simEndIdx));
fprintf('Mean last-1s error without control       = %.6e\n',mean(ErrEnergyNo(tailStart:simEndIdx)));
fprintf('Mean last-1s error under APAIDSOC         = %.6e\n',mean(ErrEnergy(tailStart:simEndIdx)));
fprintf('lambda_cond_2                            = %.6f\n',lambda_cond_2);
fprintf('Fig.1 asynchronous windows; Fig.2 controller; Fig.3 follower; Fig.4 leader; Fig.5 synchronization error; Fig.6 no-control error.\n');
fprintf('==============================================================\n');
