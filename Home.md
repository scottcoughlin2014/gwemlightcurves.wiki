Welcome to the gwemlightcurves wiki!

The first snippet of code to be reviewed is to make sure that the samples are being read correctly

    def read_posterior_samples(filename_samples):

        data_out = {}
        lines = [line.rstrip('\n') for line in open(filename_samples)]
        data = np.loadtxt(filename_samples,skiprows=1)
        line = lines[0]
        params = line.split("\t")
        params = filter(None, params)

        for ii in xrange(len(params)):
            param = params[ii]

            data_out[param] = data[:,ii]

I propose to change the reading of the data to as follows

    def read_posterior_samples(filename_samples):

        from astropy.table import Table
        data_out = Table.read(filename_samples, format='ascii')
        return data_out

next is to make sure the transformation of the parameters in data_out into `lamba1` and `lambda2` values is correct

    def tidal_lambda_from_tilde(mass1, mass2, lam_til, dlam_til):
        """
        Determine physical lambda parameters from effective parameters.
        """
        mt = mass1 + mass2
        eta = mass1 * mass2 / mt**2
        q = np.sqrt(1 - 4*eta)

        a = (8./13) * (1 + 7*eta - 31*eta**2)
        b = (8./13) * q * (1 + 9*eta - 11*eta**2)
        c = 0.5 * q * (1 - 13272*eta/1319 + 8944*eta**2/1319)
        d = 0.5 * (1 - 15910*eta/1319 + 32850*eta**2/1319 + 3380*eta**3/1319)

        lambda1 = 0.5 * ((c - d) * lam_til - (a - b) * dlam_til)/(b*c - a*d)
        lambda2 = 0.5 * ((c + d) * lam_til - (a + b) * dlam_til)/(a*d - b*c)
 
        return data_out

This function is already in lalsuite https://versions.ligo.org/cgit/lalsuite/tree/lalinference/python/lalinference/rapid_pe/lalsimutils.py#n787
Looking at https://journals.aps.org/prd/pdf/10.1103/PhysRevD.89.103012

According to equation 5:

    lamba_til = 8/13[(1+7eta+31eta^2)(lambda1+lambda2)+ sqrt(1-4eta)(1+9eta+11eta^2)(lambda1-lambda2)]

and equation 6:

    delta_lamba_til = 1/2[sqrt(1-4eta)(1-13272/1319 eta + 8944/1319 eta^2)(lambda1+lambda2)+ (1-15910/1319 eta + 32850/1319 eta^2 + 3380/1319 eta^3)(lambda1-lambda2)]

Let us make the first substitution made above

    q = np.sqrt(1 - 4*eta)

Equation 5:

    lamba_til = 8/13[(1+7eta+31eta^2)(lambda1+lambda2)+ q(1+9eta+11eta^2)(lambda1-lambda2)]

Equation 6:

    delta_lamba_til = 1/2[q(1-13272/1319 eta + 8944/1319 eta^2)(lambda1+lambda2)+ (1-15910/1319 eta + 32850/1319 eta^2 + 3380/1319 eta^3)(lambda1-lambda2)]

Let us make the second substitution made above

    a = (8./13) * (1 + 7*eta - 31*eta**2)
    b = (8./13) * q * (1 + 9*eta - 11*eta**2)
    c = 0.5 * q * (1 - 13272*eta/1319 + 8944*eta**2/1319)
    d = 0.5 * (1 - 15910*eta/1319 + 32850*eta**2/1319 + 3380*eta**3/1319)

Equation 5:

    lamba_til = a*(lambda1+lambda2)+ b*(lambda1-lambda2)]

Equation 6:

    delta_lamba_til = c(lambda1+lambda2)+ d(lambda1-lambda2)]

Two equations two unknowns
Equation 5:

    lamba_til = a*(lambda1+lambda2)+ b*(lambda1-lambda2)]
    lamba_til = lambda1*a + lambda1*b +lambda2*a - lambda2*b
    lamba_til = lambda1(a + b) +lambda2(a - b)
    [lamba_til - lambda2(a - b)]/(a + b) = lambda1
    
Equation 6:

    delta_lamba_til = c(lambda1+lambda2)+ d(lambda1-lambda2)]
    delta_lamba_til = lambda1(c+ d) +lambda2(c-d)
    [delta_lamba_til -lambda2(c-d)]/(c+ d) = lambda1

Substitute

    [lamba_til - lambda2(a - b)]/(a + b) = [delta_lamba_til -lambda2(c-d)]/(c+ d)
    lamba_til/(a + b) - delta_lamba_til/(c+ d) = lambda2(a - b)/(a + b) - lambda2(c-d)/(c+ d)
    lamba_til/(a + b) - delta_lamba_til/(c+ d) = lambda2[(a - b)/(a + b) - (c-d)/(c+ d)]
    [lamba_til/(a + b) - delta_lamba_til/(c+ d)]/[(a - b)/(a + b) - (c-d)/(c+ d)] = lambda2

Try and make lambda2 less messy

    [lamba_til/(a + b) - delta_lamba_til/(c+ d)]/[(a - q*b)/(a + b) - (c-d)/(c+ d)]

Start with the denominator

    1/[(a - b)/(a + b) - (c-d)/(c+ d)] = ((c + d) (a + b))/(2 (ad - bc)) 

lambda2 becomes

    lambda2 = [lamba_til(c + d) - delta_lamba_til(a + b)]/(2 (ad - bc))
    #from code
    lambda2 = 0.5 * ((c + d) * lam_til - (a + b) * dlam_til)/(a*d - b*c)
    **APPROVED**

now solve for lambda2 in terms of lambda1 to get lamda1 out

    [lamba_til- lambda1(a + b)]/(a-b) = lambda2   
    [lamba_til- lambda1(a + b)]= (a-b)[lamba_til(c + d) - delta_lamba_til(a + b)]/(2 (ad - bc))
    [lambda_til - (a-b)[lamba_til(c + d) - delta_lamba_til(a + b)]/(2 (ad - bc))] = lambda1(a + b)



    [lambda_til - [lamba_til(a d - b c) + lamba_til(a c - b d) - delta_lamba_til(a + b)(a-b)]/(2 (ad - bc))] = lambda1(a + b)
    [lambda_til - (1/2)lamba_til + (1/2)lamba_til(a c - b d)/((ad - bc)) - (1/2)delta_lamba_til(a + b)(a-b)/((ad - bc))] = lambda1(a + b)
    [(1/2)lamba_til + (1/2)lamba_til(a c - b d)/((ad - bc)) - (1/2)delta_lamba_til(a + b)(a-b)/((ad - bc))] = lambda1(a + b)
    (1/2)[lamba_til[1 + (a c - b d)/((ad - bc))] - delta_lamba_til(a + b)(a-b)/((ad - bc))] = lambda1(a + b)
    (1/2)[lamba_til/(a+b)[1 + (a c - b d)/((ad - bc))] - delta_lamba_til(a-b)/((ad - bc))] = lambda1

((a - b) (c + d))/((a + b) (a d - b c))

Reduce again

    