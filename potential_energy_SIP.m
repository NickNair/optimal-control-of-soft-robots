



clear
syms real

v = 1;

syms q0 q1 m g 

q = [q0;q1];

th0 = 4*q0 - 6*q1;
th1 = -6*q0 + 12*q1;

% Define Fresnel S and C (symbolically)
S = @(w) fresnels(w);
C = @(w) fresnelc(w);

% Define intermediate expressions
arg1 = (th0 + v*th1) / sqrt(pi*th1);
arg0 = th0 / sqrt(pi*th1);

cos_term = cos(th0^2 / (2*th1));
sin_term = sin(th0^2 / (2*th1));
scale = sqrt(pi/th1);

y = ( cos_term * scale * ( C(arg1) - C(arg0) ) + ...
            sin_term * scale * ( S(arg1) - S(arg0) ) );

Vg_0 = m * g * double(simplify(subs(y, [q0, q1], [1e-5, 0]))) ;

Vg = Vg_0 - m * g * y ;
% Display nicely
% disp('Expression for yv/L:')
% pretty(yv_over_L)

dVg_dq = simplify( gradient(Vg,q ) );


d2Vg_d2q = simplify( jacobian(dVg_dq, q) );

d2Vg_d2q_val = simplify(subs(d2Vg_d2q, [q0, q1], [1e-5, 0]));

