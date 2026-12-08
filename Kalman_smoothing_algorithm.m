function [PSD,F,P_LF,P_HF,LF_HF_ratio,HF_nu,LF_nu] = Kalman_smoothing_algorithm(x,p,UC,gamma,fs,error_treshold)
        % The Kalman smoothing algorithm estimates the time-varying spectrum of
        % the signal. Based on the approach described in Tarvainen et al.
        % "Time-varying analysis of heart rate variability signals with a Kalman smoother algorithm." Physiol Meas. 2006; 27 (3): 225-239.
        %
        % Inputs:
        % x             Signal (column vector)
        % p             AR model order. For example, this can be selected using
        %               FPE, AIC, or MDL.
        % UC            Update coefficient
        % gamma         Adaptation coefficient
        % fs            Sampling frequency
        % error_treshold Error threshold used during initialization
        %
        % Outputs:
        % PSD           Time-varying power spectral density estimate
        % F             Frequency vector
        % P_LF          LF power 
        % P_HF          HF power
        % LF_HF_ratio   LF-to-HF power ratio
        % HF_nu         Normalized HF power
        % LF_nu         Normalized LF power
        %
        % Algorithm overview: HRV dynamics are estimated using a state-space
        % model with time-varying AR parameters. The AR parameters are estimated
        % in two steps: Kalman filtering followed by fixed-interval smoothing.
        %
        % Initialize the algorithm.
        % Signal length
        N = length(x);

        % Calculate the running variance of x. See the following explanation of
        % a running standard deviation:
        % https://www.johndcook.com/blog/standard_deviation/
        % Other methods can also be used to estimate the signal variance at each
        % time point.
        M = zeros(N,1);
        S = zeros(N,1);
        sigma_x = zeros(N,1);
        M(1,1) = x(1,1);
        S(1,1) = 0;

        for k = 2:N
            M(k,1) = M(k-1,1)+((x(k,1)-M(k-1,1))/k);
            S(k,1) = S(k-1,1)+(x(k,1)-M(k-1))*(x(k,1)-M(k,1));
            sigma_x(k,1) = S(k,1)/(k-1);
        end
        

        I = eye(p); % p-by-p identity matrix

        % Ce and Cv control the rate of change of the state estimate (theta).
        sigma_e = zeros(N,1); % Observation-noise variance; updated at each step
        sigma_w = zeros(N,1); % State-noise covariance coefficient

        % Initialize the state-noise covariance coefficient. It is updated at
        % each step.
        % sigma_w(1:N,1) = UC*Ce(1:N,1)/sigma_x;

        Cv = zeros(p,p,N); % State-noise covariance matrices (p-by-p, one per step)
       
        % Initialize theta, the prediction error, the Kalman gain, and matrix A
        % for the iterative smoothing procedure.
        theta = zeros(p,N);
        P = zeros(p,p,N);
        C_tilde_theta = zeros(p,p,N);
        K = zeros(p,N);
        A = zeros(p,p,N);
       
        % Estimate initial values for theta and the error covariance C_tilde_theta.
        % Run a short segment backward from the start of the signal and repeat
        % until the error covariance converges. Use the resulting theta and
        % C_tilde_theta values to initialize the forward pass. This step can be
        % omitted when enough data are available before the time of interest,
        % because the algorithm will have time to converge.
        %
        % Set the initial values.

        % Initialize the values for the backward pass.
        if ~isempty(error_treshold)
             C_tilde_theta = zeros(p,p,round(N/5)+1);
             C_tilde_theta(:,:,round(N/5)+1)=I;
             P(:,:,round(N/5)+1)=I;%initial value
             P(:,:,round(N/5))=I;%initial value
             P(:,:,round(N/5)-1)=I;%initial value
       
             error = 1;
            while error > error_treshold
                for t = round(N/5):-1:1 % Run backward, updating the parameters. remember t-1 is t+1 when adjusting parameters P, K, etc.
                  
                  if error > error_treshold
                      
                      %Calculate observation matrix
                      H = x(t+1:1:t+p)';
                      % Calculate the one-step prediction error: the difference between the
                      % measured value and its estimate based on the previous observation.
                      eps(t) = x(t)-H*theta(:,t+1);
                      %Calculate observation noise variance
                      sigma_e(t,1) = gamma*sigma_e(t+1,1)+(1-gamma)*eps(t)^2;
                      %calculate state noise covariance
                      sigma_w(t,1) = UC*sigma_e(t,1)/sigma_x(t,1);
                      Cv(:,:,t) = sigma_w(t,1)*I;
            
                      % Calculate the Kalman gain vector
                      K(:,t) = P(:,:,t+1)*H'/(H*P(:,:,t+1)*H'+sigma_e(t,1));
                      % Calculate the evolution of state parameters
                      theta(:,t) = theta(:,t+1)+K(:,t)*eps(t);
                      %Calculate C_theta_tilde =  covariance of state estimation error
                      C_tilde_theta(:,:,t) = (I-K(:,t)*H)*P(:,:,t+1);
                      P(:,:,t) = (I-K(:,t)*H)*P(:,:,t+1)+Cv(:,:,t);
                      P_in = P(:,:,t);
                      theta_in = theta(:,t);
                      C_tilde_in = C_tilde_theta(:,:,t);
                      error = sum(abs(diag(C_tilde_theta(:,:,t))-diag(C_tilde_theta(:,:,t+1)))); %covariance matrix converges when its "trace" e.g. diagonal values converges
                  end
                end
            end
    
            % Reinitialize the values for the forward pass.
            I = eye(p); % p-by-p identity matrix
            sigma_e = zeros(N,1); % Observation-noise variance
            sigma_w = zeros(N,1); % State-noise covariance coefficient

            % Initialize the state-noise covariance matrices.
            Cv = zeros(p,p,N); % State-noise covariance matrices (p-by-p, one per step)


            P= zeros(p,p,N);
            P(:,:,p)=P_in;%initial value
            % Initialize theta, the prediction error, the Kalman gain, and matrix A
            % for the iterative smoothing procedure.
            theta = zeros(p,N);
            theta(:,p) = theta_in;
            eps = zeros(N,1);
            C_tilde_theta = zeros(p,p,N);
            C_tilde_theta(:,:,p) = C_tilde_in;
            K = zeros(p,N);
           
        end

        % Step 1: Kalman filtering
        for t = p+1:N
            %Calculate observation matrix
            H = x(t-1:-1:t-p)';
            %Calculate one step prediction error (difference between measured x and last observation estimated x)
            eps(t) = x(t)-H*theta(:,t-1);
            %Calculate observation noise variance at each step
            sigma_e(t,1) = gamma*sigma_e(t-1,1)+(1-gamma)*eps(t)^2;
            %Calculate state noise covariance at each step
            sigma_w(t,1) = UC*sigma_e(t,1)/sigma_x(t,1);
            Cv(:,:,t) = sigma_w(t,1)*I;
            
            %Calculate Kalman gain vector
            K(:,t) = P(:,:,t-1)*H'/(H*P(:,:,t-1)*H'+sigma_e(t,1));
            % Calculate the evolution of state parameters
            theta(:,t) = theta(:,t-1)+K(:,t)*eps(t);
            %Calculate C_theta_tilde =  covariance of state estimation error
            C_tilde_theta(:,:,t) = (I-K(:,t)*H)*P(:,:,t-1);
            P(:,:,t) = (I-K(:,t)*H)*P(:,:,t-1)+Cv(:,:,t);
        end
        

        % Step 2: Smoothing
        theta_S = zeros(p,N);
        theta_S(:,N)=theta(:,N);
        C_tilde_theta_S = zeros(p,p,N);
        C_tilde_theta_S(:,:,N) = C_tilde_theta(:,:,N);

        % Apply fixed-interval smoothing
        for t = N-1:-1:1
          A(:,:,t) = C_tilde_theta(:,:,t)/(C_tilde_theta(:,:,t)+Cv(:,:,t)); 
          theta_S(:,t) = theta(:,t)+A(:,:,t)*(theta_S(:,t+1)-theta(:,t)); %Smoothed theta estimates
          C_tilde_theta_S(:,:,t) =  C_tilde_theta(:,:,t)+ A(:,:,t)*(C_tilde_theta_S(:,:,t+1)-(C_tilde_theta(:,:,t)+Cv(:,:,t)))*A(:,:,t)';
        end

        %calculate one step prediction error for the smoothed estimates
        %which is needed for the variance of observation error process
        e_S = zeros(N,1);
        for t = p+1:N
            %calculate observation matrix
            H = x(t-1:-1:t-p)';
            %calculate one step prediction error (difference between
            %measured x and last observation estimated x) for smoothed
            %estimates
            e_S(t,1) = x(t)-H*theta_S(:,t-1);
        end
        
        %calculate variance of the prediction error for calculating the PSD
        rho = var(e_S(round(N/5):end)); % because of the initialization exclude values from the beginning.
        %initialize parameters
        PSD = zeros(256,N);     % Time-varying PSD of the smoothed Kalman-filter estimates
        P_LF = zeros(1,N);
        P_HF = zeros(1,N);
        LF_HF_ratio = zeros(1,N);
        HF_nu = zeros(1,N);
        LF_nu = zeros(1,N);

        % Calculate the spectral estimates at each time point.
        for t = 1:N
            [H,F] = freqz(1,[1; -theta_S(:,t)],256,fs);
            PSD(:,t) = rho/fs*abs(H).^2; % Time-varying spectrum of smoothed KF estimates
            
            % Calculate the LF and HF components, the LF/HF ratio, and the normalized
            % power values.

            % Calculate the LF component of HRV.
            [~,indx_start_LF] = min(abs(F - 0.04));
            [~,indx_end_LF] = min(abs(F - 0.15));
            component = 0;
            % Sum the LF power across frequencies from 0.04 to 0.15 Hz.
            for fj = indx_start_LF:indx_end_LF
            component = component + PSD(fj,t)*(F(fj)-F(fj-1));
            end
            P_LF(1,t)=component;

            
            % Calculate the HF component.
            component = 0;
            [~,indx_end_HF] = min(abs(F - 0.4));
            % Sum the HF power across frequencies from 0.15 to 0.4 Hz.
            for fj = indx_end_LF:indx_end_HF
            component = component + PSD(fj,t)*(F(fj)-F(fj-1));
            end
            P_HF(1,t)=component;

            % Calculate the LF/HF ratio.
            LF_HF_ratio(1,t) = P_LF(1,t)/P_HF(1,t);
            
            % Calculate normalized HF and LF powers
            HF_nu(1,t) = P_HF(1,t)/(P_HF(1,t)+P_LF(1,t));
            LF_nu(1,t) = P_LF(1,t)/(P_HF(1,t)+P_LF(1,t));

        end
    

end

