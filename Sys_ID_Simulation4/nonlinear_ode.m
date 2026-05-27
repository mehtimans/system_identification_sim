function dxx = nonlinear_ode(tt, xx, tgrid, u, e)
    x  = xx(1);
    xd = xx(2);

    % zero-order hold index
    Ts = tgrid(2) - tgrid(1);
    k  = floor(tt/Ts) + 1;
    k  = max(1, min(k, numel(u)));

    uk = u(k);
    ek = e(k);

    xdd = -1.5*xd*abs(xd) ...
      -0.2*cos(x) ...
      -0.003*exp(-abs(x)) ...
      + uk + ek;

    dxx = [xd; xdd];
end