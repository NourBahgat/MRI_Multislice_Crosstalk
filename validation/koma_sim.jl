using KomaMRI
using DelimitedFiles
out = normpath(joinpath(@__DIR__, "..", "results", "validation"))
mkpath(joinpath(out,"koma"))
# Support both a complex transverse state and explicit Cartesian fields.
function components(s,n)
    for (a,b,c) in ((:Mx,:My,:Mz),(:x,:y,:z))
        if all(k->hasproperty(s,k),(a,b,c))
            return (vec(collect(getproperty(s,a))),vec(collect(getproperty(s,b))),vec(collect(getproperty(s,c))))
        end
    end
    for (a,b) in ((:xy,:z),(:Mxy,:Mz),(:Mxy,:z),(:xy,:Mz))
        if hasproperty(s,a) && hasproperty(s,b)
            xy=vec(collect(getproperty(s,a))); zz=vec(collect(getproperty(s,b)))
            return (real.(xy),imag.(xy),zz)
        end
    end
    if s isa AbstractVector && length(s)==n && n>0
        v=first(s)
        for (a,b,c) in ((:Mx,:My,:Mz),(:x,:y,:z))
            if all(k->hasproperty(v,k),(a,b,c))
                return (getproperty.(s,a),getproperty.(s,b),getproperty.(s,c))
            end
        end
        for (a,b) in ((:xy,:z),(:Mxy,:Mz))
            if hasproperty(v,a) && hasproperty(v,b)
                xy=getproperty.(s,a); return (real.(xy),imag.(xy),getproperty.(s,b))
            end
        end
    end
    for k in (:M,:mag,:magnetization,:state)
        if hasproperty(s,k) && getproperty(s,k)!==s
            return components(getproperty(s,k),n)
        end
    end
    error("Unknown state layout: $(typeof(s)); properties=$(propertynames(s))")
end
files=sort(filter(f->endswith(f,".seq"),readdir(joinpath(out,"sequences"))))
if !isempty(ARGS)
    files=filter(f->splitext(f)[1] in ARGS,files)
end
isempty(files) && error("No matching Pulseq sequences")
for file in files
    name=splitext(file)[1]
    z=vec(readdlm(joinpath(out,"sequences",name*"_z.csv"),Float64)); n=length(z)
    obj=Phantom(x=zeros(n),y=zeros(n),z=z,ρ=ones(n),T1=fill(.809,n),T2=fill(.101,n))
    seq=read_seq(joinpath(out,"sequences",file))
    params=Dict{String,Any}("gpu"=>false,"precision"=>"f64","Δt"=>1e-6,"Δt_rf"=>2.5e-7,"return_type"=>"state")
    state=simulate(obj,seq,Scanner();sim_params=params)
    println(name," state: ",typeof(state)," properties: ",propertynames(state))
    mx,my,mz=components(state,n)
    @assert length(mx)==length(my)==length(mz)==n
    @assert all(isfinite,mx) && all(isfinite,my) && all(isfinite,mz)
    open(joinpath(out,"koma",name*".csv"),"w") do io
        println(io,"z,Mx,My,Mz")
        writedlm(io,hcat(z,mx,my,mz),',')
    end
    println("SAVED ",name," (",n," spins)")
end
