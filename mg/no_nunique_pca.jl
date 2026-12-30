# 输入数值由按列正态化的全队列矩阵直接导出，省去重复的文本解析。
using LinearAlgebra, Statistics, MultivariateStats
ids = readlines(ARGS[1])
scratch, modulepath, dest = ARGS[2:4]
BLAS.set_num_threads(parse(Int, ARGS[5]))
chroms = vcat(string.(1:22), ["X"])
files = [joinpath(scratch, "chr"*c*".mapped.bin") for c in chroms]
sizes = [div(filesize(f), length(ids)*sizeof(Float64)) for f in files]
function fit_blocks(files, sizes, d)
    X = Matrix{Float64}(undef, d, sum(sizes))
    offset = 0
    for (file,n) in zip(files,sizes)
        read!(file, @view X[:,offset+1:offset+n])
        offset += n
    end
    # 与 MultivariateStats 0.10.4 的 :auto 分派相同。保留非宽矩阵的原始 SVD。
    if d >= size(X,2)
        return PhenotypePCA.fit_pca(X; backend=:cpu, eigen_backend=:cpu)
    end
    # 复用 Statistics.covm 的中心化顺序。先释放整张表，再分配完整谱所需的空间。
    mv = MultivariateStats.preprocess_mean(X, nothing)
    X .-= mv
    C = Statistics.covzm(X, 2)
    X = nothing
    GC.gc(false)
    return MultivariateStats.pcacov(C, mv; maxoutdim=d, pratio=1)
end

# 宽矩阵 CPU 分支只用项目已经固定版本的两个统计库，避免加载未参与本次计算的 CUDA。
if length(ids) >= sum(sizes)
    include(modulepath)
end
fit = fit_blocks(files, sizes, length(ids))
P=fit.proj[:,1:10]
@assert maximum(abs, transpose(P)*P-I)<1e-8
open(dest,"w") do io
    println(io, join(vcat(["covariate"],ids),'\t'))
    for j in 1:10
        println(io,join(vcat(["phenotype_PC$j"],string.(P[:,j])),'\t'))
    end
end
println("PCA samples=",length(ids)," features=",sum(sizes)," PCs=10")
