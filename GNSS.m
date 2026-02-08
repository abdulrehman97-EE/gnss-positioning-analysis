%% Task 1
close all force;
fname='gnss_log_2025_04_10_08_05_18.nmea';

%Reading file
positions=Fct_readNMEA_alt(fname);

% extracting latitude and longitude
lat=[positions.Latitude]';
lon=[positions.Longitude]';
alt=[positions.Altitude]';

%Plotting data on google map
geoscatter(lat,lon)
title('User path (Latitude vs Longitude)');
%geobasemap('satellite');

%% Task 3

load SatPos_Vel.mat;

% Extract satellite positions for the first time epoch.
% squeeze to remove singleton dimensions
sat_x = squeeze(SatPosVel(1,:,1));  
sat_y = squeeze(SatPosVel(2,:,1));
sat_z = squeeze(SatPosVel(3,:,1));

% Convert ECEF to lat, lon, alt for geoplot3
lla = ecef2lla([sat_x' sat_y' sat_z']); % Create 3D Earth 

% Plot on a 3D Earth using geoglobe+geoplot3
uif = uifigure("Name","LEO Constellation");
g = geoglobe(uif);            % 3D Earth  
hold(g,"on");

% Plot the satelites
geoplot3(g, lla(:,1), lla(:,2), lla(:,3),"o", "MarkerSize", 5, "LineWidth", 2);


%% Task 3 (alternative implementation)

% setup the 3D Figure
figure('Name', 'LEO Constellation');
hold on;      
grid on;      
axis equal;   % scales it to be equal for panning
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');

%  Create earth reference sphere
R_earth = 6371000;         % radius of earth
[sx, sy, sz] = sphere(50); % generate sphere with resolution 50

% Plot the Earth surface with color blue and 50% transparent
surf(sx*R_earth, sy*R_earth, sz*R_earth,'FaceColor', [0 0 1], 'FaceAlpha', 0.5);          


% plot3 for plotting 3D satellites points
plot3(sat_x, sat_y, sat_z, 'r.', 'MarkerSize', 12);

view(120,20); % Set the camera angle to a nice 3D view
title('LEO Constellation');
legend('Earth', 'Satellites');

%% Task 4
% Pre-allocate store satellite count
Nsv=zeros(2,1);

maskAngle = 10;  % in degrees, elvation angle >10 deg

% loop for first two user tracks
for k=1:2

% current position
receiverLLA = [lat(k) lon(k) alt(k)];

% get all 200 satellite positions for instance k
satXYZ = squeeze(SatPosVel(1:3,:, k)).';    % 200 x 3

% check visible sats using given function
% issatvisble is logical array
[isSatVisible, satAz, satEl] = satelliteStatus(receiverLLA, maskAngle, satXYZ);

% count satellites in view 
numSatsInView = sum(isSatVisible);
Nsv(k)=numSatsInView; % sats per user
end

%% Task 5
% GDOP & Pseudoranges for first 2 points

sigma_noise = 4;  % sd of noise 
results=zeros(2,1);

for k = 1:2
    
    % true user position
    user_lla = [lat(k) lon(k) alt(k)];
    user_ecef_row = lla2ecef(user_lla); %convert from lat, long to ECEF
    true_user_pos = user_ecef_row';       % Transpose to 3x1 column
    
    % get satellite positions for for user k
    satXYZ = squeeze(SatPosVel(1:3, :, k))'; % 200 x 3
    
    % determine visible satelites
    [isSatVisible, ~, ~] = satelliteStatus(user_lla, maskAngle, satXYZ); 
    visible_indices = find(isSatVisible); %find corresding indices to positions which are true in issatvisible
    
    % initialize matrices
    H = zeros(Nsv(k), 4);
    rho = zeros(Nsv(k), 1);
    
    % construct H matrix and generate pseudoranges
    for i = 1:Nsv(k)
        sat_idx = visible_indices(i);
        sat_pos = satXYZ(sat_idx, :)'; % 3x1
        
        % geometric distance Gd
        diff_satusr = sat_pos'-true_user_pos';
        Gd = norm(diff_satusr);
        
        % Pseudorange is true gd +Gaussian Noise (4m std)  
        rho(i) = Gd+(sigma_noise*randn); % taking this into consideration has low effect on geometery

        % Filling H row by for Nsv satelites 
        unit_vec = diff_satusr/Gd;  % using Gd or rho(i) yields the same answer so noise has no effect
        H(i,:) = [unit_vec 1];
        
    end
    
    % compute GDOP 
    % GDOP = sqrt(trace((H'*H)^-1))
    G = H'*H;
    GDOP = sqrt(trace(inv(G)));
    results(k)=GDOP;

    fprintf('Point %d: Satellites = %d, GDOP = %.4f\n', k, Nsv(k), GDOP);
end

if results(1) < results(2)
    fprintf('Point 1 is better (Lower GDOP indicates better geometry).\n');
elseif results(2)< results(1)
    fprintf('Point 2 is better (Lower GDOP indicates better geometry).\n \n \n');
end

%% Task 6
% least squares

k = 2; % we are solving for the 2nd user only

% true  usr position
true_lla = [lat(k) lon(k) alt(k)];
true_ecef = lla2ecef(true_lla)'; % Transpose to [x; y; z]

% true satellite positions
% get all 200 satellites, then filter for visibility
satsXYZ = squeeze(SatPosVel(1:3, :, k))'; 
[isVis, ~, ~] = satelliteStatus(true_lla, maskAngle, satsXYZ);
visible_indices=find(isVis); % filtering indces


rho_u = zeros(Nsv(k), 1);

% loop for generate measured Pseudoranges
for i = 1:Nsv(k)
    sat_pos = satsXYZ(visible_indices(i), :)';
    
    % true geometric distance
    dist_true = norm(sat_pos-true_ecef);

    % add noise to get actual pseudoranges
    rho_u(i) = dist_true+(sigma_noise*randn); 
end


% 2 intial guesses for both parts
%  center of Earth
guess1 = [0 0 0 0]'; 

% true Position+200m
guess2 = [true_ecef(1)+200 true_ecef(2)+200 true_ecef(3)+200 0]';

guesses = {guess1, guess2};
names   = {'Guess 1: centre of earth', 'Guess 2: True+200'};


% estimate Position
for g = 1:2
    fprintf('\n%s\n', names{g});
    
    % initial State Vector
    p_curr = guesses{g};
    
    % iteration loop
    for iter = 1:10 % can be changed
        % extract current position and clock bias
        xyz_curr = p_curr(1:3); 
        cb_curr = p_curr(4);
        
        H = zeros(Nsv(k), 4);
        rho_0 = zeros(Nsv(k), 1);
        
        % build H and predicted ranges rho^0
        for i = 1:Nsv(k)
            %sat_pos = sats_vis(:, i);
            sat_pos = satsXYZ(visible_indices(i), :)';
            % geometric distance based on current guess
            r_est = norm(sat_pos-xyz_curr);
            
            % predicted rho^0
            rho_0(i) = r_est+cb_curr;
            
            % H matrix rows
            unit_vec = (xyz_curr-sat_pos)/r_est;
            H(i, :)  = [unit_vec' 1];
        end
        
        % calculating residuals rho^u-rho^0
        delta_rho = rho_u-rho_0;
        
        % solve for update
        % delta_p = (H'*H)^-1*H'*delta_rho
        % delta_p = inv(H'*H)*(H'*delta_rho);
        % rank(H)
        % delta_p = (H'*H)\(H'*delta_rho);
        % we use 'pinv (pseudo-inverse) to handle the singularity 
        delta_p = pinv(H'*H)*(H'*delta_rho);
        
        % update current guess
        p_curr = p_curr+delta_p;
        
        % check for convergence and stop if update is small
        if norm(delta_p(1:3)) < 1e-3
            fprintf('Converged in %d iterations.\n', iter);
            break;
        end
    end
    %cond(H)
 
    % checking accuracy
    final_pos = p_curr(1:3);
    error_m   = norm(final_pos-true_ecef);
    
    fprintf('Final Position Error: %.2f meters\n', error_m);
end