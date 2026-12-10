/* Gene autocomplete (native datalist) and Enter-to-analyze */
(function () {
  function attach() {
    var inp = document.getElementById('gene');
    if (inp && document.getElementById('gene-options')) inp.setAttribute('list', 'gene-options');
  }
  $(document).on('shiny:connected', function () {
    // Save files sent from R (Shinylive can't serve downloadHandler files)
    Shiny.addCustomMessageHandler('download-file', function (msg) {
      var bin = atob(msg.data), bytes = new Uint8Array(bin.length);
      for (var i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
      var url = URL.createObjectURL(new Blob([bytes], { type: msg.mime }));
      var a = document.createElement('a');
      a.href = url; a.download = msg.name; a.style.display = 'none';
      document.body.appendChild(a); a.click();
      setTimeout(function () { URL.revokeObjectURL(url); a.remove(); }, 2000);
    });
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