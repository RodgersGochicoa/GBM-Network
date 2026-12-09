/* In-app "working" overlay: shows the neural brain while R is computing.
   Appears only if work takes longer than half a second, so quick updates don't flash. */
(function () {
  function init() {
    if (!window.NeuralBrain || !window.jQuery) return;
    var el = document.createElement('div');
    el.id = 'pl-busy';
    el.setAttribute('role', 'status');
    el.setAttribute('aria-live', 'polite');
    el.innerHTML = '<canvas aria-hidden="true"></canvas><div class="pl-msg">Working</div>';
    document.body.appendChild(el);

    var brain = window.NeuralBrain(el.querySelector('canvas'), { nodes: 120 });
    var timer = null, shown = false;

    function show() { shown = true; el.classList.add('on'); brain.start(); }
    function hide() {
      clearTimeout(timer);
      if (!shown) return;
      shown = false;
      el.classList.remove('on');
      setTimeout(function () { if (!shown) brain.stop(); }, 400);
    }
    jQuery(document).on('shiny:busy', function () { clearTimeout(timer); timer = setTimeout(show, 500); });
    jQuery(document).on('shiny:idle', hide);
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
  else init();
})();