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