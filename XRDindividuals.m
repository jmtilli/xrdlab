% Calculate XRD curves for population

function R = XRDindividuals(pop,q)
  % both are in decibels to make the fitting more efficient
  prodfactor = 10 .^ (fitDE_extract_prodfactor(pop) / 10);
  sumterm = 10 .^ (fitDE_extract_sumterm(pop) / 10);
  thetaoffset = fitDE_extract_thetaoffset(pop);

  npop = size(pop,1);
  ntheta = length(q.theta);

  d = fitDE_extract_d(pop);
  x = fitDE_extract_x(pop);
  rel = fitDE_extract_rel(pop);

  nlayer = length(q.mixctx);
  npos = length(q.indices);


  R = zeros(npop,ntheta);

  for k = 1:npop
      zspace = zeros(npos,1);
      suscdata = zeros(npos,3);

      dk = d(k,:)';
      dk = dk(q.indices);

      [suscdata(end,:), basexyspace, zspace(end)] = matsusc2_premixed(q.mixctx{end}, 0, 1, x(k,end)); % substrate is fully relaxed

      for h = (npos-1):(-1):1
          l = q.indices(h);
          [suscdata(h,:), basexyspace, zspace(h)] = matsusc2_premixed(q.mixctx{l}, basexyspace, rel(k,l), x(k,l));
      end
      R(k,:) = XRDCurve(q.lambda, dk, zspace, suscdata, q.theta, q.stddevrad, thetaoffset(k));
      R(k,:) = R(k,:)*prodfactor(k) + sumterm(k);
  end
end
