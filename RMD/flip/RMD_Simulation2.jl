using Random
using Statistics
using Printf
using DelimitedFiles
using Base.Threads

const Jz = 0.395; const Jx = 0.012; const bz = -0.015; const bx = -0.32
const N = 100
const W = 0.1; const Delta = 0.01; const d_f = sqrt(2.0)
const delta_drive = 0.08
const protocol = :quadrupolar2     
const multipolar_order = 2
const epsilon_flip = 0.01       

const N_samples = 100          
const max_cycles = 50_000_000  
const rng_seed = 24680

const omega_list_pi = [6.0, 9.0, 12.0, 15.0]

const threshold_d = 0.9  

function make_record_points(max_cycles, target_total_points=8000)
    target_odd_points = target_total_points ÷ 2
    dense_early = collect(1:2:199)
    num_log_points = target_odd_points - length(dense_early)
    
    log_anchors = round.(Int, 10 .^ range(log10(200), log10(max_cycles), length=num_log_points))
    log_odd = unique([n % 2 == 0 ? n - 1 : n for n in log_anchors])
    
    all_odd = unique(vcat(dense_early, log_odd))
    all_even = all_odd .+ 1
    
    raw_records = sort(unique(vcat(all_odd, all_even)))
    rec = filter(x -> x <= max_cycles, raw_records)
    if rec[end] != max_cycles
        push!(rec, max_cycles)
    end
    return rec
end

@inline left_index(i, N)  = (i == 1) ? N : i - 1
@inline right_index(i, N) = (i == N) ? 1 : i + 1

function generate_initial_state(rng, N, W)
    theta = pi .+ 2 * W .* randn(rng, N)
    phi   = 2pi .* rand(rng, N)
    S = zeros(Float64, 3, N)
    @inbounds for i in 1:N
        st = sin(theta[i])
        S[1, i] = st * cos(phi[i]); S[2, i] = st * sin(phi[i]); S[3, i] = cos(theta[i])
    end
    return S
end

function perturb_state(rng, S, Delta)
    N = size(S, 2); Sp = zeros(Float64, 3, N)
    @inbounds for i in 1:N
        theta = acos(clamp(S[3, i], -1.0, 1.0))
        phi = atan(S[2, i], S[1, i]); phi = phi < 0 ? phi + 2pi : phi
        theta_p = theta + 2pi * Delta * randn(rng)
        phi_p   = phi   + 2pi * Delta * randn(rng)
        stp = sin(theta_p)
        Sp[1, i] = stp * cos(phi_p); Sp[2, i] = stp * sin(phi_p); Sp[3, i] = cos(theta_p)
    end
    return Sp
end

function rotate_global_x!(S, angle)
    c = cos(angle); s = sin(angle)
    N = size(S, 2)
    @inbounds for i in 1:N
        sy = S[2, i]; sz = S[3, i]
        S[2, i] = c * sy - s * sz
        S[3, i] = s * sy + c * sz
    end
end

function evolve_Hz_halfstep!(S, Jz, bz, T_half)
    N = size(S, 2)
    @inbounds for i in 1:N
        sz_bar = S[3, left_index(i, N)] + S[3, right_index(i, N)]
        theta_z = (4.0 * Jz * sz_bar + 2.0 * bz) * T_half
        c = cos(theta_z); s = sin(theta_z)
        sx = S[1, i]; sy = S[2, i]
        S[1, i] = c * sx - s * sy; S[2, i] = s * sx + c * sy
    end
end

function evolve_Hx_halfstep!(S, Jx, bx_eff, T_half)
    N = size(S, 2)
    @inbounds for i in 1:N
        sx_bar = S[1, left_index(i, N)] + S[1, right_index(i, N)]
        theta_x = (4.0 * Jx * sx_bar + 2.0 * bx_eff) * T_half
        c = cos(theta_x); s = sin(theta_x)
        sy = S[2, i]; sz = S[3, i]
        S[2, i] = c * sy - s * sz; S[3, i] = s * sy + c * sz
    end
end

function one_rmd_substep!(S, sigma, T_half)
    evolve_Hz_halfstep!(S, Jz, bz, T_half)
    bx_eff = bx + sigma * delta_drive
    evolve_Hx_halfstep!(S, Jx, bx_eff, T_half)
end

function compute_Heff(S)
    total = 0.0
    @inbounds for i in 1:N
        r = right_index(i, N)
        total += 2.0*Jz*S[3, i]*S[3, r] + 2.0*Jx*S[1, i]*S[1, r] + bz*S[3, i] + bx*S[1, i]
    end
    return total / N
end

compute_Mz(S) = mean(@view S[3, :])

function compute_decorrelator(S, Sp)
    diff_sq = 0.0
    @inbounds for i in 1:N
        diff_sq += (S[1, i] - Sp[1, i])^2 + (S[2, i] - Sp[2, i])^2 + (S[3, i] - Sp[3, i])^2
    end
    return sqrt(diff_sq / N) / d_f
end

function base_blocks(order)
    if order == 0
        return [1], [-1]
    end
    plus = [1]; minus = [-1]
    for _ in 1:order
        plus_new = vcat(plus, minus); minus_new = vcat(minus, plus)
        plus, minus = plus_new, minus_new
    end
    return plus, minus
end

function main()
    println("检测到活跃线程数: ", Threads.nthreads())
    rng = MersenneTwister(rng_seed)
    
    record_cycles = make_record_points(max_cycles)
    nrec = length(record_cycles)
    println("启动终极采样策略，共记录数据点数: ", nrec)
    
    macro_seq = rand(rng, [-1, 1], max_cycles)
    base_plus, base_minus = base_blocks(multipolar_order)
    
    sample_seeds = rand(rng, UInt, N_samples)
    
    tau_list_mean = zeros(Float64, length(omega_list_pi))
    tau_list_std  = zeros(Float64, length(omega_list_pi))

    for (w_idx, w_val) in enumerate(omega_list_pi)
        omega = w_val * pi
        T_half = pi / omega
        println("====================================================")
        @printf("开始构建 RM-DTC (omega/pi = %.1f, order = %d)\n", w_val, multipolar_order)
        
        thread_Heff = zeros(Float64, nrec, N_samples)
        thread_Mz   = zeros(Float64, nrec, N_samples)
        thread_d    = zeros(Float64, nrec, N_samples)

        @threads for sample in 1:N_samples
            rng_sample = MersenneTwister(sample_seeds[sample])
            S  = generate_initial_state(rng_sample, N, W)
            Sp = perturb_state(rng_sample, S, Delta)
            
            rec_idx = 1
            next_record = record_cycles[rec_idx]

            for cycle in 1:max_cycles
                block = macro_seq[cycle] == 1 ? base_plus : base_minus
                
                for sigma in block
                    one_rmd_substep!(S, sigma, T_half)
                    one_rmd_substep!(Sp, sigma, T_half)
                end
                
                rotate_global_x!(S, pi + epsilon_flip)
                rotate_global_x!(Sp, pi + epsilon_flip)
                
                if cycle == next_record
                    thread_Heff[rec_idx, sample] = compute_Heff(S)
                    thread_Mz[rec_idx, sample]   = compute_Mz(S)
                    thread_d[rec_idx, sample]    = compute_decorrelator(S, Sp)
                    
                    rec_idx += 1
                    if rec_idx > nrec; break; end
                    next_record = record_cycles[rec_idx]
                end
            end
        end

        Heff_mean = vec(mean(thread_Heff, dims=2))
        Mz_mean   = vec(mean(thread_Mz, dims=2))
        d_mean    = vec(mean(thread_d, dims=2))
        
        tau_samples = zeros(Float64, N_samples)
        for s in 1:N_samples
            cross_idx = findfirst(x -> x > threshold_d, thread_d[:, s])
            if cross_idx === nothing
                tau_samples[s] = max_cycles
            else
                tau_samples[s] = record_cycles[cross_idx]
            end
        end
        
        tau_list_mean[w_idx] = mean(tau_samples)
        tau_list_std[w_idx]  = std(tau_samples)
        
        @printf("  [自动提取成功] 锁定平均热化时间 tau = %.2e ± %.2e (d > 0.9)\n", tau_list_mean[w_idx], tau_list_std[w_idx])

        outmat = hcat(Float64.(record_cycles), Heff_mean, Mz_mean, d_mean)
        filename = @sprintf("data_RMDTC_omega_%.1f.csv", w_val)
        
        open(filename, "w") do io
            writedlm(io, ["MacroCycle" "H_eff" "Mz" "Decorrelator"], ',')
            writedlm(io, outmat, ',')
        end
        println("  演化数据已保存至: ", filename)
    end
    
    tau_outmat = hcat(omega_list_pi, tau_list_mean, tau_list_std)
    open("data_tau_scaling_RMDTC.csv", "w") do io
        writedlm(io, ["omega_pi" "tau_mean" "tau_std"], ',')
        writedlm(io, tau_outmat, ',')
    end
    
    println("====================================================")
    println("阶段二：RM-DTC 两亿次演化与标度律提取全部完成！汇总已保存至: data_tau_scaling_RMDTC.csv")
end

main()