# Runs in GitHub Actions after shinylive::export().
# Adds the obsidian-brain startup screen, title and favicon to site/index.html,
# so the loader shows while Shinylive starts R in the browser.
site <- "site"
www  <- file.path("app", "www")
idx  <- file.path(site, "index.html")
if (!file.exists(idx)) stop("site/index.html not found; run shinylive::export first")

boot_dir <- file.path(site, "boot")
dir.create(boot_dir, showWarnings = FALSE)
files <- c("neural.js", "boot.js", "boot.css", "logo-dark.png", "emblem.png")
ok <- file.copy(file.path(www, files), boot_dir, overwrite = TRUE)
if (!all(ok)) stop("Could not copy: ", paste(files[!ok], collapse = ", "))

html <- paste(readLines(idx, warn = FALSE), collapse = "\n")
if (!grepl("</head>", html, fixed = TRUE) || !grepl("</body>", html, fixed = TRUE)) {
  warning("index.html has no </head> or </body>; startup screen not added")
  quit(save = "no", status = 0)
}

title <- "<title>GBM Network Dashboard</title>"
html <- if (grepl("<title>", html, fixed = TRUE)) sub("<title>[^<]*</title>", title, html) else
  sub("</head>", paste0(title, "\n</head>"), html, fixed = TRUE)

head_add <- paste(
  '<link rel="icon" type="image/png" href="boot/emblem.png">',
  '<link rel="preconnect" href="https://fonts.googleapis.com">',
  '<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>',
  '<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Atkinson+Hyperlegible:wght@400;700&family=Josefin+Sans:wght@300;400;600&display=swap">',
  '<link rel="stylesheet" href="boot/boot.css">',
  sep = "\n")
body_add <- paste(
  '<div id="pl-boot" role="status" aria-live="polite">',
  '  <canvas aria-hidden="true"></canvas>',
  '  <img class="pl-boot-logo" src="boot/logo-dark.png" alt="Pointer Lab">',
  '  <p class="pl-boot-msg">Starting R in your browser</p>',
  '  <p class="pl-boot-note">The first visit can take up to a minute. Later visits are usually faster.</p>',
  '</div>',
  '<script src="boot/neural.js"></script>',
  '<script src="boot/boot.js"></script>',
  sep = "\n")

html <- sub("</head>", paste0(head_add, "\n</head>"), html, fixed = TRUE)
html <- sub("</body>", paste0(body_add, "\n</body>"), html, fixed = TRUE)
writeLines(html, idx)
cat("Startup screen added to", idx, "\n")