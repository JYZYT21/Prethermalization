using Random
using Printf
using Base.Threads
using DelimitedFiles

function run_dtc_scaling_only()
    Random.seed!(1008)
    J_z = 0.399; J_x = 0.011; b_z = -0.016; b_x = -0.3 
    N = 100          
    N_samples = 100  
    W = 0.1          
    Delta = 0.01     
    d_f = sqrt(2.0)    
    
    omega_list_pi = collect(0.75:0.05:1.45) 
    
    max_cycles = 500_000_000
    threshold_d = 0.9

    println("系统检测到活跃线程数: ", Threads.nthreads())
    println("将要扫描的频率点数: ", length(omega_list_pi))

    rng_main = MersenneTwister(1008)
    sample_seeds = rand(rng_main, UInt, N_samples)

    tau_list_mean = zeros(Float64, length(omega_list_pi))
    tau_list_std  = zeros(Float64, length(omega_list_pi))

    for w_idx in 1:length(omega_list_pi)
        omega = omega_list_pi[w_idx] * pi
        T = pi / omega

        @printf("开始计算 omega/pi = %.1f ...\n", omega_list_pi[w_idx])

        tau_samples = zeros(Float64, N_samples)

        @threads for s in 1:N_samples
            rng_sample = MersenneTwister(sample_seeds[s] + w_idx) 
            
            theta = pi .+ 2.0 * W .* randn(rng_sample, N)
            phi = 2.0 * pi .* rand(rng_sample, N)

            S = zeros(Float64, 3, N)
            S[1, :] .= sin.(theta) .* cos.(phi)
            S[2, :] .= sin.(theta) .* sin.(phi)
            S[3, :] .= cos.(theta)

            delta_theta = 2.0 * pi * Delta .* randn(rng_sample, N)
            delta_phi = 2.0 * pi * Delta .* randn(rng_sample, N)
            Sp = zeros(Float64, 3, N)
            Sp[1, :] .= sin.(theta .+ delta_theta) .* cos.(phi .+ delta_phi)
            Sp[2, :] .= sin.(theta .+ delta_theta) .* sin.(phi .+ delta_phi)
            Sp[3, :] .= cos.(theta .+ delta_theta)

            reached_threshold = false

            for cycle in 1:max_cycles
                for i in 1:N
                    S[2, i] = -S[2, i]
                    S[3, i] = -S[3, i]
                    Sp[2, i] = -Sp[2, i]
                    Sp[3, i] = -Sp[3, i]
                end

                for i in 1:N
                    left = i == 1 ? N : i - 1
                    right = i == N ? 1 : i + 1

                    sz_bar = S[3, left] + S[3, right]
                    theta_z = (4.0 * J_z * sz_bar + 2.0 * b_z) * T
                    sx = S[1, i]; sy = S[2, i]
                    S[1, i] = sx * cos(theta_z) - sy * sin(theta_z)
                    S[2, i] = sx * sin(theta_z) + sy * cos(theta_z)

                    spz_bar = Sp[3, left] + Sp[3, right]
                    thetap_z = (4.0 * J_z * spz_bar + 2.0 * b_z) * T
                    spx = Sp[1, i]; spy = Sp[2, i]
                    Sp[1, i] = spx * cos(thetap_z) - spy * sin(thetap_z)
                    Sp[2, i] = spx * sin(thetap_z) + spy * cos(thetap_z)
                end

                for i in 1:N
                    left = i == 1 ? N : i - 1
                    right = i == N ? 1 : i + 1

                    sx_bar = S[1, left] + S[1, right]
                    theta_x = (4.0 * J_x * sx_bar + 2.0 * b_x) * T
                    sy = S[2, i]; sz = S[3, i]
                    S[2, i] = sy * cos(theta_x) - sz * sin(theta_x)
                    S[3, i] = sy * sin(theta_x) + sz * cos(theta_x)

                    spx_bar = Sp[1, left] + Sp[1, right]
                    thetap_x = (4.0 * J_x * spx_bar + 2.0 * b_x) * T
                    spy = Sp[2, i]; spz = Sp[3, i]
                    Sp[2, i] = spy * cos(thetap_x) - spz * sin(thetap_x)
                    Sp[3, i] = spy * sin(thetap_x) + spz * cos(thetap_x)
                end

                sum_diff_sq = 0.0
                for i in 1:N
                    sum_diff_sq += (S[1,i] - Sp[1,i])^2 + (S[2,i] - Sp[2,i])^2 + (S[3,i] - Sp[3,i])^2
                end
                d_val = sqrt(sum_diff_sq / N) / d_f
                
                if d_val > threshold_d
                    tau_samples[s] = cycle
                    reached_threshold = true
                    break 
                end
            end
            
            if !reached_threshold
                tau_samples[s] = max_cycles
            end
        end

        tau_list_mean[w_idx] = sum(tau_samples) / N_samples
        var_sum = 0.0
        for s in 1:N_samples
            var_sum += (tau_samples[s] - tau_list_mean[w_idx])^2
        end
        tau_list_std[w_idx] = sqrt(var_sum / (N_samples - 1))

        @printf("  [完成] tau_cycle = %.2e ± %.2e\n", tau_list_mean[w_idx], tau_list_std[w_idx])
    end

    tau_outmat = hcat(omega_list_pi, tau_list_mean, tau_list_std)
    filename = "data_tau_scaling_Floquet.csv"
    open(filename, "w") do io
        writedlm(io, ["omega_pi" "tau_mean" "tau_std"], ',')
        writedlm(io, tau_outmat, ',')
    end
    println("====================================================")
    println("所有频率演化完毕！标度律汇总已保存至: ", filename)
end

run_dtc_scaling_only()