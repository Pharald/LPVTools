/*
 * copy-code.js
 * Automatically wraps every <pre> block in a .code-block container
 * and adds a "Copy" button that copies the code to the clipboard.
 *
 * Usage: include this file at the end of <body> in any HTML page:
 *   <script src="js/copy-code.js"></script>
 */

(function () {
    'use strict';

    // ----------------------------------------------------------
    // Clipboard fallback for older browsers / file:// protocol
    // ----------------------------------------------------------
    function copyToClipboard(text) {
        if (navigator.clipboard && navigator.clipboard.writeText) {
            return navigator.clipboard.writeText(text);
        }
        return new Promise(function (resolve, reject) {
            var textarea = document.createElement('textarea');
            textarea.value = text;
            textarea.style.position = 'fixed';
            textarea.style.opacity = '0';
            document.body.appendChild(textarea);
            textarea.select();
            try {
                document.execCommand('copy');
                resolve();
            } catch (err) {
                reject(err);
            }
            document.body.removeChild(textarea);
        });
    }

    // ----------------------------------------------------------
    // Create a single .code-block wrapper around a <pre>
    // ----------------------------------------------------------
    function wrapPreElement(pre) {
        // Skip if already wrapped
        if (pre.parentElement && pre.parentElement.classList.contains('code-block')) {
            return;
        }

        // Create wrapper
        var wrapper = document.createElement('div');
        wrapper.className = 'code-block';

        // Insert wrapper before <pre>, then move <pre> inside
        pre.parentNode.insertBefore(wrapper, pre);
        wrapper.appendChild(pre);

        // Create copy button
        var button = document.createElement('button');
        button.className = 'copy-btn';
        button.textContent = 'Copy';

        // Attach click handler
        button.addEventListener('click', function () {
            var codeElement = wrapper.querySelector('code');
            var codeText = codeElement ? codeElement.innerText : pre.innerText;

            copyToClipboard(codeText).then(function () {
                button.textContent = 'Copied!';
                button.classList.add('copied');
                setTimeout(function () {
                    button.textContent = 'Copy';
                    button.classList.remove('copied');
                }, 2000);
            }).catch(function (err) {
                console.error('Copy failed:', err);
            });
        });

        wrapper.appendChild(button);
    }

    // ----------------------------------------------------------
    // Run on DOMContentLoaded — find all <pre> class="codeinput" and wrap them
    // ----------------------------------------------------------
    function init() {
        var codeBlocks = document.querySelectorAll('pre.codeinput');
        codeBlocks.forEach(wrapPreElement);
    }

    if (document.readyState === 'loading') {
        document.addEventListener('DOMContentLoaded', init);
    } else {
        // DOM already parsed (script loaded after DOM)
        init();
    }
})();