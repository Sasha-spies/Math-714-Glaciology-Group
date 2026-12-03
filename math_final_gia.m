%% Parameters
delta_x = 0.01;          % spatial step
x_max   = 100;           % spatial extent
x = (0:round(x_max/delta_x)-1) * delta_x;   % same as np.arange(0, x_max, delta_x)
rho_i = 910;             % kg/m^3
rho_a = 3300;            % kg/m^3
tau   = 3000;
k     = 1000;            % timestep, years
max_time = 1000000;      % maximum time
times = 0:k:max_time-1;  % time range (same as np.arange(0, max_time, k))

%% Initial conditions
nx = numel(x);
nt = numel(times);

initial_bed = zeros(1, nx);       % flat bed
beds = zeros(nt+1, nx);           % output array
beds(1, :) = initial_bed;

% Ice overburden, same at every timestep
H_profile = (linspace(-1, 1, nx).^2) * -1000 + 1001;
H = repmat(H_profile, nt+1, 1);

%% Time stepping
for n = 1:nt
    w = (rho_i/rho_a) * H(n, :);
    beds(n+1, :) = (beds(n, :) + k*w/tau) / (1 + k/tau);
end
%% Animate H and beds on a single plot
n_frames_to_show = 40;                % only the part where things change
frames = 1:min(n_frames_to_show, size(beds, 1));

figure('Color', 'w');
hold on;
hH = plot(x, H(1, :),    'b', 'LineWidth', 1.5);
hB = plot(x, -beds(1, :), 'r', 'LineWidth', 1.5);
hold off;

xlim([x(1) x(end)]);
ylim([min([H(:); -beds(:)]), max([H(:); -beds(:)])*1.05]);
xlabel('x');
ylabel('Elevation / thickness (m)');
legend([hH hB], {'H (ice thickness)', 'Bed'}, 'Location', 'best');
grid on;
ttl = title(sprintf('t = %d years', 0));

for f = frames
    set(hH, 'YData', H(f, :));
    set(hB, 'YData', -beds(f, :));
    set(ttl, 'String', sprintf('t = %d years', (f-1)*k));
    drawnow;
    pause(0.1);                       % 0.1 s per frame
end