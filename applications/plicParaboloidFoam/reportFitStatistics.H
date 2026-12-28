/*---------------------------------------------------------------------------*\
  Copyright (C) 2026 Yash Girish Shah

  Report global fitting success and failure counts.
\*---------------------------------------------------------------------------*/

label successful = 0;
label failed = 0;

forAll(alpha, i)
{
    if (curvature.status()[i] == 0)
    {
        ++successful;
    }
    else if (curvature.status()[i] > 0)
    {
        ++failed;
    }
}

reduce(successful, sumOp<label>());
reduce(failed, sumOp<label>());

Info<< "Successful fits: " << successful
    << "; failed fits/reconstructions: " << failed << nl;

// ************************************************************************* //
