function [W,U_users,S_diag,g_eff] = precoder_svd(H_est,K,Nr)
% PRECODER_SVD - Multi-user Block Diagonalization.
%
% H_est: (K*Nr) x Mt
% W: Mt x (K*Nr)
% U_users{k}: Nr x Nr
% g_eff: ganhos efetivos ordenados por utilizador e stream
%
% Potencia total normalizada para Mr=K*Nr.

    [Mr,Mt] = size(H_est);
    Mr_expected = K*Nr;

    if Mr ~= Mr_expected
        error('H_est deve ter K*Nr linhas.');
    end

    if Mt < Mr
        error('BD requer Mt >= K*Nr.');
    end

    W = zeros(Mt,Mr);
    U_users = cell(K,1);
    S_diag = zeros(Mr,1);

    % ---------------------------------------------------------
    % Caso Nr=1 e Mt=K: inversao direta, com potencia igual
    % por utilizador (colunas individualmente normalizadas).
    % ---------------------------------------------------------
    if Nr==1 && Mt==Mr

        T = H_est\eye(Mr);
        col_norms = sqrt(sum(abs(T).^2,1));

        if any(col_norms < eps)
            error('BD: canal singular ou numericamente degenerado.');
        end

        W_raw = T./col_norms;
        P_raw = sum(abs(W_raw(:)).^2);

        beta = sqrt(Mr/P_raw);
        W = beta*W_raw;

        for k = 1:K
            U_users{k} = 1;
        end

        S_diag = (1./col_norms).';
        g_eff = beta*S_diag;
        return;
    end

    % ---------------------------------------------------------
    % Caso quadrado Nr>1:
    % H^{-1}(:,idx_k) pertence ao nullspace dos outros users.
    % ---------------------------------------------------------
    if Mt==Mr
        T = H_est\eye(Mr);

        for k = 1:K
            idx = (k-1)*Nr+(1:Nr);
            Tk = T(:,idx);

            [Qk,~] = qr(Tk,0);

            Hk_eff = H_est(idx,:)*Qk;
            [Uk,Sk,Vk] = svd(Hk_eff,'econ');

            W(:,idx) = Qk*Vk;
            U_users{k} = Uk;

            S_diag(idx) = diag(Sk);
        end

    else
        % -----------------------------------------------------
        % Caso geral Mt>Mr: nullspace de H dos outros users.
        % -----------------------------------------------------
        for k = 1:K
            idx = (k-1)*Nr+(1:Nr);
            idx_others = setdiff(1:Mr,idx);

            Hk = H_est(idx,:);
            H_others = H_est(idx_others,:);

            % QR completo: as ultimas colunas de Q formam
            % uma base ortonormal do nullspace de H_others.
            [Qfull,~] = qr(H_others');

            null_dim = Mt-size(H_others,1);

            if null_dim < Nr
                error('Nullspace insuficiente para Nr streams.');
            end

            V_null = Qfull(:,end-null_dim+1:end);

            Hk_eff = Hk*V_null;
            [Uk,Sk,Vk] = svd(Hk_eff,'econ');

            % Nr = 1: o run_simulation descarta o combinador (U_users = []),
            % por isso a fase de Uk (escalar unitario) e absorvida no feixe
            % para que Hk*W(:,k) = Sk seja real positivo.
            if Nr == 1
                Vk = Vk*Uk';
                Uk = 1;
            end

            W(:,idx) = V_null*Vk(:,1:Nr);
            U_users{k} = Uk(:,1:Nr);

            S_diag(idx) = diag(Sk(1:Nr,1:Nr));
        end
    end

    % Normalizacao global: trace(W*W') = Mr.
    P_raw = sum(abs(W(:)).^2);

    if ~isfinite(P_raw) || P_raw <= eps
        error('BD: potencia do precodificador invalida.');
    end

    beta = sqrt(Mr/P_raw);
    W = beta*W;

    g_eff = beta*S_diag;
end