function [Integrand_G, ...
    IntegrandPrime_G, ...
    IntegrandPrimePrime_G, ...
    D6_Integrand_G, ...
    D6_IntegrandPrime_G, ...
    D6_IntegrandPrimePrime_G, ...
    Integrand_K, ...
    Integrand_DK, ...
    Integrand_DDK, ...
    D6_Integrand_K, ...
    D6_Integrand_DK, ...
    D6_Integrand_DDK] = defineFunctions_ArnoldProblem_vectorized_intval(a)
%DEFINEFUNCTIONS_ARNOLDPROBLEM_VECTORIZED_INTVAL
% Vectorized integrands and their EXACT sixth x-derivatives for Arnold's
% Morse-function enumeration problem. Suitable for MATLAB and INTLAB.
%
% Output order is identical to defineFunctions_ArnoldProblem.m.
% Every returned function has signature f(x,z), accepts scalar or array x,
% and supports scalar z or arrays of compatible sizes. All products,
% quotients, and powers acting on x or z are elementwise.
%
% The historical input 'a' is kept for compatibility. The original
% defineFunctions_ArnoldProblem.m overwrites it with a=1; it is therefore
% not used in the integrands. This version does not modify the caller's a.
%
% Let Q(x,z)=1+(2*x-x^2)*z+x^4*z^2/4, and G(z)=int Q^(-1/2) dx.
% K(z)=G(z)+2*z*G'(z). Derivatives labelled Prime/ D/ DD are with
% respect to z; derivatives labelled D6 are SIXTH partial derivatives
% with respect to x, holding z fixed.
%
% The D6 functions use a short exact Taylor-coefficient recurrence,
% NOT finite differences, and NOT the enormous expanded symbolic formulas.
% The recurrence uses only arithmetic operations and principal fractional
% powers, so INTLAB encloses its value wherever the branch is analytic.
% The caller's validated quadrature must separately check that Q avoids
% the principal square-root branch cut on every complex integration disk.

if nargin < 1
    a = 1; %#ok<NASGU>
end

Integrand_G               = @(x,z) arnold_value(x,z,1);
IntegrandPrime_G          = @(x,z) arnold_value(x,z,2);
IntegrandPrimePrime_G     = @(x,z) arnold_value(x,z,3);
D6_Integrand_G            = @(x,z) arnold_sixth_x(x,z,1);
D6_IntegrandPrime_G       = @(x,z) arnold_sixth_x(x,z,2);
D6_IntegrandPrimePrime_G  = @(x,z) arnold_sixth_x(x,z,3);

Integrand_K               = @(x,z) arnold_value(x,z,4);
Integrand_DK              = @(x,z) arnold_value(x,z,5);
Integrand_DDK             = @(x,z) arnold_value(x,z,6);
D6_Integrand_K            = @(x,z) arnold_sixth_x(x,z,4);
D6_Integrand_DK           = @(x,z) arnold_sixth_x(x,z,5);
D6_Integrand_DDK          = @(x,z) arnold_sixth_x(x,z,6);
end


function y = arnold_value(x,z,which)
% Compact exact formulas for the integrands. Operations are elementwise.
x2 = x.^2;
x4 = x2.^2;
z2 = z.^2;
A  = 2.*x - x2;
Q  = 1 + z.*A + (z2.*x4)./4;
Qz = A + (z.*x4)./2;
Qzz = x4./2;

% The explicit sqrt agrees with the principal branch used in the proof.
% Reuse the common denominator Q^(3/2).
sqrtQ = sqrt(Q);
D3 = Q.*sqrtQ;

switch which
    case 1  % G integrand = Q^(-1/2)
        y = 1./sqrtQ;

    case 2  % d/dz of G integrand
        y = -Qz./(2.*D3);

    case 3  % d^2/dz^2 of G integrand
        y = (3.*Qz.^2 - 2.*Qzz.*Q)./(4.*Q.*D3);

    case 4  % K integrand = (Q-z*Qz) Q^(-3/2)
        P = 1 - (z2.*x4)./4;
        y = P./D3;

    case 5  % d/dz of K integrand
        P = 1 - (z2.*x4)./4;
        Pz = -(z.*x4)./2;
        y = (Pz.*Q - (3/2).*P.*Qz)./(Q.*D3);

    case 6  % d^2/dz^2 of K integrand
        P = 1 - (z2.*x4)./4;
        Pz = -(z.*x4)./2;
        Pzz = -x4./2;
        numer = Pzz.*Q.^2 - 3.*Pz.*Q.*Qz ...
            - (3/2).*P.*Q.*Qzz + (15/4).*P.*Qz.^2;
        y = numer./(Q.^2.*D3);

    otherwise
        error('Unknown Arnold integrand index.');
end
end


function y = arnold_sixth_x(x,z,which)
% Evaluate d^6/dx^6 [P(x,z)*Q(x,z)^(-s)] exactly, by Taylor jets.
%
% We form q_k from Q(x+t,z)=sum_{k=0}^4 q_k*t^k, and p_k from
% P(x+t,z)=sum p_k*t^k. If Q(x+t,z)^(-s)=sum u_n*t^n, then
%
%   u_0 = Q(x,z)^(-s),
%   u_n = -1/(n*q_0) sum_{k=1}^{min(4,n)}
%                  (n+(s-1)*k) * q_k * u_{n-k}.
%
% Finally, the derivative is 6!*sum_{k=0}^6 p_k*u_{6-k}.
% These are algebraic identities, not a numerical Taylor approximation.

x2 = x.^2;
x3 = x2.*x;
x4 = x2.^2;
z2 = z.^2;

% Coefficients in ascending powers of t (cell index k+1 = degree k).
q = { ...
    1 + z.*(2.*x-x2) + (z2.*x4)./4, ...
    z.*(2-2.*x) + z2.*x3, ...
    -z + (3/2).*z2.*x2, ...
    z2.*x, ...
    z2./4};

% Q_z(x+t,z):
qz = { ...
    (2.*x-x2) + (z.*x4)./2, ...
    (2-2.*x) + 2.*z.*x3, ...
    -1 + 3.*z.*x2, ...
    2.*z.*x, ...
    z./2};

% Q_zz(x+t,z):
qzz = {x4./2, 2.*x3, 3.*x2, 2.*x, 1/2};

switch which
    case 1
        % G: Q^(-1/2).
        s = 1/2;
        p = {1};

    case 2
        % G_z: (-Q_z/2)*Q^(-3/2).
        s = 3/2;
        p = poly_scale(qz,-1/2);

    case 3
        % G_zz: (3*Q_z^2/4 - Q_zz*Q/2)*Q^(-5/2).
        s = 5/2;
        p = poly_lincomb2( ...
            poly_conv6(qz,qz), 3/4, ...
            poly_conv6(qzz,q), -1/2);

    case 4
        % K: P*Q^(-3/2), P=1-z^2*x^4/4.
        s = 3/2;
        p = { ...
            1 - (z2.*x4)./4, ...
            -z2.*x3, ...
            -(3/2).*z2.*x2, ...
            -z2.*x, ...
            -z2./4};

    case {5,6}
        % P and its first two z-derivatives, as Taylor polynomials in x.
        P = { ...
            1 - (z2.*x4)./4, ...
            -z2.*x3, ...
            -(3/2).*z2.*x2, ...
            -z2.*x, ...
            -z2./4};
        Pz = { ...
            -(z.*x4)./2, ...
            -2.*z.*x3, ...
            -3.*z.*x2, ...
            -2.*z.*x, ...
            -z./2};

        if which == 5
            % K_z: (P_z*Q - 3*P*Q_z/2)*Q^(-5/2).
            s = 5/2;
            p = poly_lincomb2( ...
                poly_conv6(Pz,q), 1, ...
                poly_conv6(P,qz), -3/2);
        else
            % K_zz: N*Q^(-7/2), where
            % N = P_zz*Q^2 - 3*P_z*Q*Q_z
            %     - (3/2)*P*Q*Q_zz + (15/4)*P*Q_z^2.
            s = 7/2;
            Pzz = {-x4./2, -2.*x3, -3.*x2, -2.*x, -1/2};
            qq = poly_conv6(q,q);
            qqz = poly_conv6(q,qz);
            qqzz = poly_conv6(q,qzz);
            qzqz = poly_conv6(qz,qz);
            t1 = poly_conv6(Pzz,qq);
            t2 = poly_conv6(Pz,qqz);
            t3 = poly_conv6(P,qqzz);
            t4 = poly_conv6(P,qzqz);
            p = cell(1,7);
            for j = 1:7
                p{j} = t1{j} - 3.*t2{j} ...
                    - (3/2).*t3{j} + (15/4).*t4{j};
            end
        end

    otherwise
        error('Unknown sixth-derivative index.');
end

% Taylor coefficients of Q^(-s).
u = cell(1,7);
u{1} = 1./(q{1}.^s);
for n = 1:6
    sumTerms = 0;
    for k = 1:min(4,n)
        sumTerms = sumTerms + (n+(s-1)*k).*q{k+1}.*u{n-k+1};
    end
    u{n+1} = -sumTerms./(n.*q{1});
end

% Extract the sixth derivative; p_j=0 for omitted high degrees.
coefficient = 0;
for k = 0:min(6,numel(p)-1)
    coefficient = coefficient + p{k+1}.*u{7-k};
end
y = 720.*coefficient;
end


function c = poly_conv6(a,b)
% Product of Taylor polynomials, truncated after the t^6 coefficient.
na = numel(a)-1;
nb = numel(b)-1;
c = cell(1,7);
for n = 0:6
    tmp = 0;
    for k = max(0,n-nb):min(n,na)
        tmp = tmp + a{k+1}.*b{n-k+1};
    end
    c{n+1} = tmp;
end
end


function c = poly_scale(a,scale)
% Multiply each Taylor coefficient by a scalar.
c = cell(size(a));
for k = 1:numel(a)
    c{k} = scale.*a{k};
end
end


function c = poly_lincomb2(a,scaleA,b,scaleB)
% Linear combination of Taylor polynomials; coefficients up to degree 6.
c = cell(1,7);
for k = 1:7
    ak = 0;
    bk = 0;
    if k <= numel(a), ak = a{k}; end
    if k <= numel(b), bk = b{k}; end
    c{k} = scaleA.*ak + scaleB.*bk;
end
end
