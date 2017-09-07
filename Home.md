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

        return data_out