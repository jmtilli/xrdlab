% This is the main fitting code. It is called
% ctx = fitRandSearch(ctx)
% where ctx is the fitting context provided by fitRandSearch_init

% One call iterates the algorithm only once. A complete fit requires many
% iterations, the number of which depends on the dimensionality and complexity
% of the fitness function.

% You can get fitnesses and parameters of the best individual and the median
% individual by calling the functions fitRandSearch_best, fitRandSearch_best_fitness,
% fitRandSearch_median and fitRandSearch_median_fitness. Comparing the fitnesses of the best
% individual and the median individual is helpful in determining when to stop
% fitting.

function ctx = fitRandSearch(ctx)
  % Normalize parameters to range [0,1]. Due to the simplicity of RandSearch,
  % normalization is not normally necessary. In order to calculate the
  % covariance matrix accurately, the parameters must not differ by too many
  % orders of magnitude, so in this case we have to normalize the parameters.
  normalizedpop = (ctx.pop - ctx.p_min_m) ./ (ctx.dp_m);
  normalizedpop(find(not(finite(normalizedpop)))) = 0;

  M = median(normalizedpop);
  [T,lambda] = eig(cov(normalizedpop));
  % For some reason this seems to have imaginary parts...
  T = real(T);
  sqrtlambda = real(sqrt(lambda));

  nnew = ctx.npop;
  % Generate new individuals. Has median 0 and covariance is identity matrix
  pop2 = ctx.km*randn(nnew, ctx.nparam);

  % Rotate and scale the coordinates back and denormalize them
  pop2 = pop2 * sqrtlambda * T' + ones(nnew,1)*M;
  pop2 = ctx.p_min_m + pop2.*ctx.dp_m;

  % replace all the parameters that are outside the limits by random values
  outside = ((pop2 < ctx.p_min_m) | (pop2 > ctx.p_max_m));
  pop2 = outside.*[ctx.p_min_m + ctx.dp_m.*rand(nnew,ctx.nparam)] + not(outside).*pop2;

  % evaluate fitnesses for new trial population
  E2 = feval(ctx.fitnessfunc, pop2, ctx.q);

  % New population: 
  ctx.pop = [ctx.pop; pop2];
  ctx.E = [ctx.E; E2];
  [ctx.E, indices] = sort(ctx.E);
  ctx.pop = ctx.pop(indices,:);
  ctx.E = ctx.E(1:ctx.npop, :);
  ctx.pop = ctx.pop(1:ctx.npop, :);

  %% Another tournament-based selection.
  %newchoices = (E2<ctx.E)*ones(1,ctx.nparam);
  %ctx.pop = newchoices.*pop2 + not(newchoices).*ctx.pop;
  %ctx.E = min(ctx.E, E2);
  %% Sort by fitness
  %[ctx.E,indices] = sort(ctx.E);
  %ctx.pop = ctx.pop(indices,:);

  ctx.cycle = ctx.cycle + 1;
end
