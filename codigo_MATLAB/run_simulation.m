function results = run_simulation(config)
% RUN_SIMULATION - Monte Carlo MU-MIMO downlink
%
% Convencao:
%   Ptot = Mr
%   Es por stream = 1
%   sigma_n2 = 1/(Nbs*EbN0)
%
% O ruido e adicionado fisicamente antes dos combinadores.
% Capacity: soma das taxas por stream, tratando interferencia como ruido.
% Capacity_WF: limite cooperativo baseado nos valores singulares de H.
% Capacity_PA: water-filling nos beams ZF/BD, apenas com CSI perfeito.

    Mt = config.Mt;
    K = config.K;
    Nr = config.Nr;
    Nc = config.Nc;

    mode = config.mode;
    NSlot = config.NSlot;

    EbN0_dB = config.EbN0_dB(:);
    chan_err = config.chan_err_var;
    prec = config.precoder;

    target_errors = getopt(config,'target_errors',Inf);
    min_slots = getopt(config,'min_slots',10);

    % Capacidade/SINR medidas so nos primeiros cap_slots slots: nesses slots
    % todos os pontos estao ativos em todas as tecnicas (mesma semente), logo
    % ZF, SVD e MMSE veem os mesmos canais. Evita que a paragem antecipada
    % (que depende dos erros de BER) faca a media sobre slots diferentes.
    cap_slots = getopt(config,'cap_slots',min_slots);
    cap_slots = min(cap_slots,min_slots);
    do_wf = getopt(config,'compute_wf',chan_err==0);

    if isfield(config,'seed') && ~isempty(config.seed)
        rng(config.seed,'twister');
    end

    switch mode
        case 'QPSK'
            M = 4;
        case '16QAM'
            M = 16;
        otherwise
            error('Modulacao desconhecida: %s',mode);
    end

    if ~any(strcmp(prec,{'ZF','SVD','MMSE'}))
        error('Precodificador desconhecido: %s',prec);
    end

    if Mt < K*Nr
        error('Mt tem de ser >= K*Nr para esta simulacao.');
    end

    Nbs = log2(M);
    Mr = K*Nr;
    NEN = numel(EbN0_dB);

    EbN0 = 10.^(EbN0_dB/10);
    sig_n2 = 1./(Nbs*EbN0);
    sig_dim = sqrt(sig_n2/2);

    bit_err = zeros(NEN,1);
    n_bits = zeros(NEN,1);

    err_en = zeros(NEN,1);
    ref_en = zeros(NEN,1);

    n_samp = zeros(NEN,1);

    cap_s = zeros(NEN,1);
    cap_s2 = zeros(NEN,1);
    cap_pa = zeros(NEN,1);
    cap_wf = zeros(NEN,1);

    psig_s = zeros(NEN,1);
    pint_s = zeros(NEN,1);
    nf_s = zeros(NEN,1);
    sinr_s = zeros(NEN,1);

    slots_n = zeros(NEN,1);
    n_cap = zeros(NEN,1);

    evm_smp = nan(NEN,NSlot*Nc);

    snr_dep = strcmp(prec,'MMSE');

    % PA so e aplicada a ZF/BD com CSI perfeito.
    do_pa = (chan_err==0) && ...
            any(strcmp(prec,{'ZF','SVD'}));

    active = true(NEN,1);

    tic;
    prog_step = max(1,ceil(NSlot/10));

    for slot = 1:NSlot

        if ~any(active)
            break;
        end

        H = gen_channel(Mt,K,Nr,Nc,config.channel_type);
        H_est = add_channel_error(H,chan_err);

        slots_n(active) = slots_n(active)+1;

        for n = 1:Nc

            Hn = H(:,:,n);
            Hn_est = H_est(:,:,n);

            if ~snr_dep
                [W,U_users,g_eff] = ...
                    design_precoder(prec,Hn_est,K,Nr,0);

                [P_sig,P_int,noise_factor] = ...
                    stream_powers(Hn,W,U_users,K,Nr);

                colpow = sum(abs(W).^2,1).';
            end

            if do_wf
                lambda = svd(Hn).^2;
            end

            for ie = find(active).'

                if snr_dep
                    [W,U_users,g_eff] = ...
                        design_precoder(prec,Hn_est,K,Nr,sig_n2(ie));

                    [P_sig,P_int,noise_factor] = ...
                        stream_powers(Hn,W,U_users,K,Nr);

                    colpow = sum(abs(W).^2,1).';
                end

                % Transmissao
                bits = randi([0 1],Nbs*Mr,1);
                xk = modulate_bits(bits,mode);

                yk_clean = Hn*(W*xk);

                % Ruido complexo branco: E[|n_i|^2] = sigma_n2
                noise = sig_dim(ie)* ...
                    (randn(Mr,1)+1j*randn(Mr,1));

                yk = yk_clean+noise;

                % Combinadores por utilizador
                yc = yk;

                if ~isempty(U_users) && Nr>1
                    for k = 1:K
                        idx_k = (k-1)*Nr+(1:Nr);
                        Uk = U_users{k};

                        yc(idx_k) = Uk'*yk(idx_k);
                    end
                end

                % Equalizacao por ganho efetivo de cada stream
                if numel(g_eff) ~= Mr
                    error(['O precodificador devolveu %d ganhos, mas ' ...
                           'sao esperados %d.'],numel(g_eff),Mr);
                end

                if any(abs(g_eff)<1e-14)
                    warning('Ganho efetivo quase nulo na equalizacao.');
                end

                yk_eq = yc./g_eff;

                % BER
                bits_hat = demodulate_symbols(yk_eq,mode);

                bit_err(ie) = bit_err(ie)+sum(bits~=bits_hat);
                n_bits(ie) = n_bits(ie)+numel(bits);

                % EVM
                [evm_i,e_en,r_en] = compute_evm(xk,yk_eq);

                err_en(ie) = err_en(ie)+e_en;
                ref_en(ie) = ref_en(ie)+r_en;

                n_samp(ie) = n_samp(ie)+1;
                evm_smp(ie,n_samp(ie)) = evm_i;

                % SINR e capacidade (so nos primeiros cap_slots slots)
                if slots_n(ie) <= cap_slots
                    noise_power = sig_n2(ie)*noise_factor;

                    sinr = P_sig./max(P_int+noise_power,eps);
                    sinr = max(real(sinr),0);

                    c = sum(log2(1+sinr));

                    cap_s(ie) = cap_s(ie)+c;
                    cap_s2(ie) = cap_s2(ie)+c^2;

                    psig_s(ie) = psig_s(ie)+mean(P_sig);
                    pint_s(ie) = pint_s(ie)+mean(P_int);
                    nf_s(ie) = nf_s(ie)+mean(noise_factor);
                    sinr_s(ie) = sinr_s(ie)+mean(sinr);

                    % Water-filling nos beams ZF/BD.
                    % P_sig/colpow remove a norma do beam; o ruido
                    % pos-combinador inclui noise_factor.
                    if do_pa
                        gamma_pa = P_sig ./ ...
                            max(colpow,eps) ./ ...
                            max(sig_n2(ie)*noise_factor,eps);

                        cap_pa(ie) = cap_pa(ie)+ ...
                            waterfill_capacity(gamma_pa,Mr);
                    end

                    % Limite cooperativo: todos os recetores em conjunto.
                    if do_wf
                        cap_wf(ie) = cap_wf(ie)+ ...
                            waterfill_capacity(lambda/sig_n2(ie),Mr);
                    end

                    n_cap(ie) = n_cap(ie)+1;
                end

            end
        end

        % Paragem antecipada por ponto de Eb/N0
        done = (bit_err>=target_errors) & (slots_n>=min_slots);
        active(done) = false;

        if mod(slot,prog_step)==0 || slot==NSlot
            fprintf('%s: slot %d/%d (%d pontos ativos)\r', ...
                config.label,slot,NSlot,sum(active));
        end
    end

    fprintf('\n');

    ns = max(n_samp,1);

    BER = bit_err./max(n_bits,1);
    [ber_lo,ber_hi] = wilson_ci(bit_err,n_bits);

    % Grandezas de capacidade/SINR: media sobre os n_cap slots comuns
    nc = max(n_cap,1);

    cap_mean = cap_s./nc;

    cap_var = max(cap_s2./nc-cap_mean.^2,0).* ...
              nc./max(nc-1,1);

    cap_ci = 1.96*sqrt(cap_var./nc);

    P_sig_m = psig_s./nc;
    P_int_m = pint_s./nc;
    noise_factor_m = nf_s./nc;
    sinr_mean = sinr_s./nc;

    results.BER = BER;
    results.BER_lo = ber_lo;
    results.BER_hi = ber_hi;

    results.Nerr = bit_err;
    results.Nbits = n_bits;

    thr = evm_thresholds();

    if strcmp(mode,'QPSK')
        evm_thr = thr.qpsk;
    else
        evm_thr = thr.qam16;
    end

    evm_mean = zeros(NEN,1);
    evm_med = zeros(NEN,1);
    evm_p90 = zeros(NEN,1);
    evm_ok = zeros(NEN,1);

    for ie = 1:NEN
        ni = n_samp(ie);

        if ni==0
            continue;
        end

        v = sort(evm_smp(ie,1:ni));

        evm_mean(ie) = mean(v);
        evm_med(ie) = v(max(1,ceil(0.50*numel(v))));
        evm_p90(ie) = v(max(1,ceil(0.90*numel(v))));
        evm_ok(ie) = mean(v<=evm_thr);
    end

    results.EVM = evm_mean;
    results.EVM_median = evm_med;
    results.EVM_p90 = evm_p90;
    results.EVM_ok = evm_ok;

    results.EVM_rms = ...
        100*sqrt(err_en./max(ref_en,eps));

    results.Capacity = cap_mean;
    results.Capacity_CI = cap_ci;

    if do_pa
        results.Capacity_PA = cap_pa./nc;
    else
        results.Capacity_PA = nan(NEN,1);
    end

    if do_wf
        results.Capacity_WF = cap_wf./nc;
    else
        results.Capacity_WF = nan(NEN,1);
    end

    results.P_sig = P_sig_m;
    results.P_int = P_int_m;
    results.NoiseFactor = noise_factor_m;

    results.SIR_dB = ...
        10*log10(P_sig_m./max(P_int_m,1e-30));

    % Media do SINR linear por stream, depois convertida para dB.
    results.SINR_dB = 10*log10(max(sinr_mean,1e-30));

    results.NSlotUsed = slots_n;
    results.NCapSamples = n_cap;
    results.EbN0_dB = EbN0_dB;
    results.label = config.label;
    results.elapsed_time = toc;
    results.config = config;

    fprintf('[Done] %s | %.1f s | slots %d-%d\n', ...
        config.label,results.elapsed_time, ...
        min(slots_n),max(slots_n));
end


function [W,U_users,g_eff] = ...
    design_precoder(name,Hest,K,Nr,sig_n2)

    switch name
        case 'ZF'
            [W,~,g_eff] = precoder_zf(Hest);
            U_users = [];

        case 'MMSE'
            [W,~,g_eff] = precoder_mmse(Hest,sig_n2);
            U_users = [];

        case 'SVD'
            [W,U_users,~,g_eff] = precoder_svd(Hest,K,Nr);

            if Nr==1
                U_users = [];
            end

        otherwise
            error('Precodificador desconhecido.');
    end
end


function v = getopt(s,name,default)
    if isfield(s,name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = default;
    end
end


function [lo,hi] = wilson_ci(x,n)
    z = 1.96;
    n = max(n,1);
    p = x./n;
    den = 1+z^2./n;
    c = (p+z^2./(2*n))./den;
    h = z*sqrt(p.*(1-p)./n+z^2./(4*n.^2))./den;
    lo = max(c-h,0);
    hi = min(c+h,1);
end