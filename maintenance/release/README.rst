

General
-------

Normally you want to only edit delete_flags and/or
paths_to_exclude. All the other files in this directory
normally do not need any editing (unless they need bugfixes).


delete_flags
------------

if you add -URABOOF to delete_flags, then "make release"
will filter the following code:

#ifdef RABOOF
    remove this 1
#endif
    keep this 1
#ifdef RABOOF
    remove this 2
#else
    keep this 2
#endif

and produce:

    keep this 1
    keep this 2
