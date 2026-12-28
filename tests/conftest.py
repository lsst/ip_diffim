# This file is part of ip_diffim.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import pytest

from lsst.afw.image import Mask


@pytest.fixture(autouse=True, scope="class")
def restoreMaskPlanes():
    """Remove the mask planes that a test class adds.

    Mask planes are shared by every mask in the process, and there is room for
    only 32 of them.

    This is class-scoped so that it runs after ``tearDownClass``. Masks that
    are kept in class attributes would otherwise not match masks made by later
    tests in the class.
    """
    initial = set(Mask(1, 1).getMaskPlaneDict())
    yield
    for name in set(Mask(1, 1).getMaskPlaneDict()) - initial:
        Mask.removeMaskPlane(name)
