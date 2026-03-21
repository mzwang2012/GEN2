for i = 1:8:20
    tmp_size = min(i+8-1,20)
    println(tmp_size)
    A = Array{Float32}(undef,4,4,tmp_size)
    A[:] .= 0
end