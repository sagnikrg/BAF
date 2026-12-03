#########################################################################
# T7.4 (was T6.1.5) (Tony 2026-12-02): the L=8 bootstrap bands, computed on the cluster.
# One job = one (theta, epsilon) point: all N realisations of the thesis circuit (circuit_dtc, random h), then the
# full bootstrap of boot_stats.jl (mbl_dtc/code/eigen_signatures) in the job, and only the bands are written.
#
#   julia eigen_boot8.jl L theta N job eps [set]
#     N:   realisations of the point (4280, 8560 at theta 0)
#     job: index into the comma separated epsilon list eps (epsilon = 1-g); the job runs only eps[job]
#     set: b8 (default), only names the file mbldtc_<set>_L<L>_theta_<theta>_<job>.hdf5
#
# Per realisation (only these two numbers are kept per realisation, as Float32):
#   EE_r  mean half chain entanglement entropy over all eigenstates (as EntanglementEE of eigen_win.jl, per realisation)
#   r_r   mean level spacing ratio (as Levelspacing of eigen_win.jl, per realisation)
# and the 2000 bin histograms of the Lazarides diag and pi_diag (in memory only; bins of boot_stats.jl hist_of).
# Bootstrap (Tony 2026-11-30, as boot_stats.jl): n of n, 2000 resamples, 2.5 % and 97.5 % quantiles; for kurt and kl
# also n/4 (lo4, up4). Moments as stats() of boot_stats.jl: variance, excess kurtosis, D_KL to the Gaussian of the same
# mean and variance. Histogram bands of the normalised histogram coarse-grained by 8 (250 bins), at every point.
#########################################################################

using Pkg, Dates, LinearAlgebra, Random, Statistics, HDF5
BLAS.set_num_threads(1)

# header without its plotting dependency (as eigen_win.jl)
function nomakie(ex)
    if ex isa Expr && ex.head == :using && any(a -> a isa Expr && a.args == [:CairoMakie], ex.args)
        return nothing
    elseif ex isa Expr && ex.head == :call && ex.args[1] == :include && length(ex.args) == 2 &&
           ex.args[2] isa String && endswith(ex.args[2], "_plots.jl")
        return nothing
    elseif ex isa Expr && ex.head == :call && ex.args[1] == :include && length(ex.args) == 2
        return Expr(:call, :include, :nomakie, ex.args[2])
    end
    return ex
end
include(nomakie, ".header/Header.jl")

# the two argument LazadiresDiagram of eigen_win.jl (from the eigenpairs already computed)
function LazadiresDiagram(EigA, Eigvec)
    EigvecNew=phase_ordered_eigvecs(EigA,Eigvec)[2];
    localdim=length(eigvals(Z));
    dim=convert(Int64,floor(log(size(EigvecNew)[1])/log(localdim)))
    Xi=copy(kron(Z,kron_power(I(localdim),(dim-1))));
    return real.(conj(transpose(EigvecNew))*Xi*EigvecNew)
end

# bootstrap pieces, as in boot_stats.jl
const nb=2000; const dx=2/nb; const x=[-1+(i-0.5)*dx for i in 1:nb]; const nboot=2000
hist_of!(c,vals)=(for y in vals; c[clamp(floor(Int,(y+1)/dx)+1,1,nb)]+=1; end; c)
function stats(c)
    P=c./(sum(c)*dx)
    m=sum(P.*x)*dx
    v=sum(P.*(x.-m).^2)*dx
    k=sum(P.*(x.-m).^4)*dx/v^2-3
    logQ=-(x.-m).^2 ./(2v).-0.5*log(2pi*v)
    D=sum(i->P[i]>0 ? P[i]*(log(P[i])-logQ[i])*dx : 0.0,eachindex(P))
    return v,k,D
end
coarse(P,n=8)=[mean(view(P,(i-1)*n+1:i*n)) for i in 1:div(length(P),n)]
qs(v)=(quantile(v,0.025),quantile(v,0.975))
# the resampled histograms (counts / bs) of bs units drawn with replacement, nboot times
function resampled(A,bs)
    n=size(A,2); out=Vector{Vector{Float64}}()
    for blk in Iterators.partition(1:nboot,200)
        C=zeros(Float32,n,length(blk)); for j in 1:length(blk), _ in 1:bs; C[rand(1:n),j]+=1; end
        Zc=A*C; for j in 1:length(blk); push!(out,Float64.(Zc[:,j])./bs); end
    end
    return out
end
meanboot(v,bs)=[mean(view(v,rand(1:length(v),bs))) for _ in 1:nboot]

L=parse(Int, ARGS[1]); thetastr=ARGS[2]; theta=parse(Float64, thetastr)
N=parse(Int, ARGS[3]); job=parse(Int, ARGS[4])
epsilonstr=split(ARGS[5], ","); epsstr=String(epsilonstr[job]); epsilon=parse(Float64, epsstr)
set= length(ARGS) >= 6 ? ARGS[6] : "b8"
seed=rand(RandomDevice(), UInt32); Random.seed!(seed)
Ntot=2^L

EE_r=zeros(Float32,N); r_r=zeros(Float32,N)
HD=zeros(Float32,nb,N); HP=zeros(Float32,nb,N)

t_ed = @elapsed for itr in 1:N
    h=rand(L)*2*pi; J=rand(L-1)*pi
    A=circuit_dtc(L, theta, epsilon, h, J)
    eigA,eigvecA=eigen(A)
    r_r[itr]=MeanLevelSpacingRatio(eigA)
    s=0.0; for j in 1:Ntot; s+=EntanglementEntropy(eigvecA[:,j], L); end
    EE_r[itr]=s/Ntot
    Corr=LazadiresDiagram(eigA,eigvecA)
    hist_of!(view(HD,:,itr),diag(Corr)); hist_of!(view(HP,:,itr),pi_diag(Corr))
end

eg="L$(L)/theta$(thetastr)/epsilon$(epsstr)"
file=h5open("mbldtc_$(set)_L$(L)_theta_$(thetastr)_$(job).hdf5","cw")
t_boot = @elapsed begin
    file[eg*"/N"]=N
    file[eg*"/EE_r"]=EE_r; file[eg*"/r_r"]=r_r
    for (nm,v) in (("EE",EE_r),("r",r_r))
        B=meanboot(Float64.(v),N); q=qs(B)
        file[eg*"/$nm/mean"]=mean(Float64.(v)); file[eg*"/$nm/lo"]=q[1]; file[eg*"/$nm/up"]=q[2]
    end
    bs=N; bs4=max(1,div(N,4))
    for (nm,H) in (("Diag",HD),("PiDiag",HP))
        g=eg*"/$nm"
        m=vec(sum(H,dims=2))./N
        file[g*"/hist_mean"]=m                      # mean counts per realisation, 2000 bins on [-1,1]
        v,k,D=stats(Float64.(m)); file[g*"/var"]=v; file[g*"/kurt"]=k; file[g*"/kl"]=D
        R=resampled(H,bs); R4=resampled(H,bs4)
        Sb=[stats(c) for c in R]; Sb4=[stats(c) for c in R4]
        for (i,q) in ((1,"var"),(2,"kurt"),(3,"kl"))
            a=qs(getindex.(Sb,i)); b=qs(getindex.(Sb4,i))
            file[g*"/$(q)_lo"]=a[1]; file[g*"/$(q)_up"]=a[2]; file[g*"/$(q)_lo4"]=b[1]; file[g*"/$(q)_up4"]=b[2]
        end
        Q=reduce(hcat,[coarse(c./(sum(c)*dx)) for c in R])
        file[g*"/coarse_mean"]=coarse(Float64.(m)./(sum(m)*dx))
        file[g*"/coarse_lo"]=[qs(Q[i,:])[1] for i in axes(Q,1)]
        file[g*"/coarse_up"]=[qs(Q[i,:])[2] for i in axes(Q,1)]
    end
end

attrs=attributes(file)
attrs["Date/Time"]=string(Dates.now())
attrs["[ENV] Processor Type"]=string(Sys.CPU_NAME)
attrs["[ENV] Julia Version"]=string(VERSION)
attrs["[ENV] Container OS"]="Debian12"
attrs["[ENV] Number of Threads"]=string(Threads.nthreads())
attrs["[ENV] Code"]=read(@__FILE__, String)
attrs["[ENV] Julia Environment"]="julia-1.9.4-08-08-24.tar.gz"
attrs["METADATA"]="T7.4 (was T6.1.5): L=$(L) bootstrap bands of one point of the MBL-DTC unitary (circuit_dtc, random h), theta=$(theta), epsilon=$(epsstr): N realisations, per realisation the mean half chain EE (EE_r) and level spacing ratio (r_r); the full bootstrap (n of n, 2000 resamples, 95 %; kurt/kl/var also n/4) of the mean EE, <r> and of the moments (var, excess kurtosis, D_KL to the Gaussian) and the coarse (8 bins) normalised histograms of the Lazarides diag and pi diag, as boot_stats.jl."
attrs["Author"]="Sagnik Ghosh"
attrs["Cluster"]="BAF"
attrs["[Parameters] h"]="2pi"
attrs["[Parameters] J"]="pi"
attrs["[Parameters] L"]=L
attrs["[Parameters] theta"]=theta
attrs["[Parameters] epsilon"]=epsilon
attrs["[Parameters] N"]=N
attrs["[Parameters] job"]=job
attrs["[Parameters] seed"]=Int(seed)
attrs["Time ED"]=t_ed
attrs["Time bootstrap"]=t_boot
close(file)
println("done: L=$L theta=$thetastr eps=$epsstr N=$N  ED $(round(t_ed,digits=1)) s  bootstrap $(round(t_boot,digits=1)) s")
