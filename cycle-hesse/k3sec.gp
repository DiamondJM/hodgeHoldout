\\ height-4 sections (x of degree <= 4, y of degree <= 6) of y^2 = x^3 + A x + B over F_q[T], brute force over x
secs(A, B, q) = {
  my(g = ffprimroot(ffgen(q, 'a)), F = [0], res = List(), x, f, s, n = 0);
  F = vector(q, i, if(i == 1, 0*g, g^(i-2)));
  forvec(v = vector(5, i, [1, q]),
    x = sum(i = 1, 5, F[v[i]]*'T^(i-1));
    f = x^3 + A*x + B;
    if (poldegree(f) <= 12 && issquare(f, &s), listput(res, [x, s])));
  return(res);
}
