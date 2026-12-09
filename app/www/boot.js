/* Hides the startup screen once the dashboard has rendered (or after 2 minutes). */
(function () {
  var boot = document.getElementById('pl-boot');
  if (!boot) return;
  var brain = window.NeuralBrain ? window.NeuralBrain(boot.querySelector('canvas'), { nodes: 160 }) : null;
  if (brain) brain.start();

  var started = Date.now();
  function appReady() {
    if (document.querySelector('.navbar')) return true;           // app rendered in this page
    var frames = document.getElementsByTagName('iframe');          // app rendered in an iframe
    for (var i = 0; i < frames.length; i++) {
      try {
        var d = frames[i].contentDocument;
        if (d && d.querySelector('.navbar')) return true;
      } catch (e) { /* cross-origin frame: keep waiting for the timeout */ }
    }
    return false;
  }
  var poll = setInterval(function () {
    if (appReady() || Date.now() - started > 120000) {
      clearInterval(poll);
      boot.classList.add('pl-hide');
      setTimeout(function () { if (brain) brain.stop(); boot.parentNode && boot.parentNode.removeChild(boot); }, 700);
    }
  }, 400);
})();