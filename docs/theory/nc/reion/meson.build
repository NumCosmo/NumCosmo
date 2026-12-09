src_site_theory_nc_reion_files = files(
    'reionization.qmd',
)

if get_option('documentation')
    foreach file : src_site_theory_nc_reion_files
        site_files += fs.copyfile(file)
    endforeach
endif
