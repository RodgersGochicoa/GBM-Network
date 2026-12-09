/* Gene autocomplete (native datalist) and Enter-to-analyze */
(function () {
  function attach() {
    var inp = document.getElementById('gene');
    if (inp && document.getElementById('gene-options')) inp.setAttribute('list', 'gene-options');
  }
  $(document).on('shiny:connected', function () {
    Shiny.addCustomMessageHandler('gene-list', function (genes) {
      var dl = document.getElementById('gene-options');
      if (!dl) { dl = document.createElement('datalist'); dl.id = 'gene-options'; document.body.appendChild(dl); }
      var frag = document.createDocumentFragment();
      (Array.isArray(genes) ? genes : [genes]).forEach(function (g) {
        var o = document.createElement('option'); o.value = g; frag.appendChild(o);
      });
      dl.innerHTML = ''; dl.appendChild(frag);
      attach();
    });
  });
  $(document).on('keydown', '#gene', function (e) {
    if (e.key === 'Enter') { e.preventDefault(); $('#analyze').click(); }
  });
})();