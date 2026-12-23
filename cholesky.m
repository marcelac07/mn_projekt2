function [X,delta, l] = cholesky(p,g, B)
%CHOLESKY rozwiązuje równanie macierzowe AX = B  metodą Cholesky'ego -
%Banachiewicza
%WE:
%   p - wektor długości n-1, podprzekątna w trójdiagonalnej hermitowskiej macierzy A
%   g- wektor długości n, główna przekątna w trójdiagonalnej hermitowskiej
%   macierzy A 
%   B- macierz nxm reprezentująca prawą strone równania
%WY:
%   X- macierz nxm będąca rozwiązaniem równania
%   delta- wektor długości n będący główną przekątna w macierzy diagonalnej
%   D w rozkładzie LDL^*
%   l - wektor długości n-1 będący drugą przekątną (pod główną przekątną)
%   macierzy dwudiagonalnej dolnej L w rozkładzie LDL^*
%autorzy: Patrycja Grzesiak i Marcela Ciborowska 

   %najpierw wyznaczamy rozkład LDL^* macierzy stworzonej z wektorów z A
    n = length(g);
    m = size(B, 2);
        
    
    delta = zeros(n, 1);
    l = zeros(n - 1, 1);
    
    delta(1) = g(1);
    for k = 2:n
        if delta(k-1) == 0
            error('Dzielenie przez zero');
        end
        l(k-1) = p(k-1) / delta(k-1);
        delta(k) = g(k) - (abs(l(k-1))^2) * delta(k-1);
    end

    %rozwiązywanie równania LDL^*X = B

    % podstawienie Y = DL^* X
    Y = zeros(n, m);
    Y(1, :) = B(1, :);
    for k = 2:n
        Y(k, :) = B(k, :) - l(k-1) * Y(k-1, :);
    end

    % podstawienie Z= L^* X
    if delta(n) == 0
        error('Dzielenie przez zero');
    end
    Z = Y ./ delta;

    % 4. Rozwiązanie L^* * X = Z 
    X = zeros(n, m);
    X(n, :) = Z(n, :);
    for k = n-1:-1:1
        X(k, :) = Z(k, :) - conj(l(k)) * X(k+1, :);
    end

end