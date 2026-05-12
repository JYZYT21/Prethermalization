using Random
using Printf
using Base.Threads
using DelimitedFiles

function run_dtc_simulation()
    Random.seed!(1008)
    J_z = 0.399; J_x = 0.011; b_z = -0.016; b_x = -0.3 
    N = 100          
    N_samples = 100  
    W = 0.1          
    Delta = 0.01     
    d_f = sqrt(2.0)    

    omega_list = [0.8, 1.0, 1.2, 1.4] .* pi
    max_cycles = 5_000_000
    
    dense_early = collect(1:300)
    log_mid = unique(round.(Int, 10 .^ range(log10(300), 4.0, length=1000)))
    log_late = unique(round.(Int, 10 .^ range(4.0, log10(max_cycles), length=6000)))
    log_combined_odd = unique([log_mid; log_late])
    log_combined_odd = [n % 2 == 0 ? n - 1 : n for n in log_combined_odd]
    log_combined_even = log_combined_odd .+ 1
    record_n = sort(unique([dense_early; log_combined_odd; log_combined_even]))
    num_records = length(record_n)

    println("系统检测到活跃线程数: ", Threads.nthreads())
    
    for w_idx in 1:length(omega_list)
        omega = omega_list[w_idx]
        T = pi / omega
        
        @printf("开始多线程计算 omega/pi = %.2f... (预计几分钟)\n", omega/pi)
        
        thread_Heff = zeros(Float64, num_records, N_samples)
        thread_Mz   = zeros(Float64, num_records, N_samples)
        thread_d    = zeros(Float64, num_records, N_samples)
        
        @threads for s in 1:N_samples
            theta = pi .+ 2.0 * W .* randn(N)
            phi = 2.0 * pi .* rand(N)
            
            S = zeros(Float64, 3, N)
            S[1, :] .= sin.(theta) .* cos.(phi)
            S[2, :] .= sin.(theta) .* sin.(phi)
            S[3, :] .= cos.(theta)
            
            delta_theta = 2.0 * pi * Delta .* randn(N)
            delta_phi = 2.0 * pi * Delta .* randn(N)
            Sp = zeros(Float64, 3, N)
            Sp[1, :] .= sin.(theta .+ delta_theta) .* cos.(phi .+ delta_phi)
            Sp[2, :] .= sin.(theta .+ delta_theta) .* sin.(phi .+ delta_phi)
            Sp[3, :] .= cos.(theta .+ delta_theta)
            
            rec_idx = 1
            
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
                
                if cycle == record_n[rec_idx]
                    sum_Heff = 0.0
                    sum_Mz = 0.0
                    sum_diff_sq = 0.0
                    
                    for i in 1:N
                        right = i == N ? 1 : i + 1
                        
                        sum_Heff += 2.0*J_z*S[3,i]*S[3,right] + 2.0*J_x*S[1,i]*S[1,right] + b_z*S[3,i] + b_x*S[1,i]
                        sum_Mz += S[3, i]
                        sum_diff_sq += (S[1,i] - Sp[1,i])^2 + (S[2,i] - Sp[2,i])^2 + (S[3,i] - Sp[3,i])^2
                    end
                    
                    thread_Heff[rec_idx, s] = sum_Heff / N
                    thread_Mz[rec_idx, s]   = sum_Mz / N
                    thread_d[rec_idx, s]    = sqrt(sum_diff_sq / N) / d_f
                    
                    rec_idx += 1
                end
            end
        end
        
        final_Heff = mean_columns(thread_Heff)
        final_Mz   = mean_columns(thread_Mz)
        final_d    = mean_columns(thread_d)
        
        filename = @sprintf("data_omega_%.2f.csv", omega/pi)
        data_to_save = hcat(record_n, final_Heff, final_Mz, final_d)
        
        open(filename, "w") do io
            writedlm(io, ["Cycle" "H_eff" "Mz" "Decorrelator"], ',')
            writedlm(io, data_to_save, ',')
        end
        println("已完成！数据已保存到 ", filename)
    end
end

function mean_columns(mat)
    rows, cols = size(mat)
    res = zeros(Float64, rows)
    for r in 1:rows
        s = 0.0
        for c in 1:cols
            s += mat[r, c]
        end
        res[r] = s / cols
    end
    return res
end

run_dtc_simulation()