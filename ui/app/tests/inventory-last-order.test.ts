/**
 * Tests for the "Last order" fields in the supplier section of the stock details panel:
 * which order counts as the last one, and which fields are shown or left out.
 */

import { describe, expect, it } from 'vitest'

import type { InventoryMaterialUnitSummary, InventoryOrderListItem } from '~/types/inventory'
import { buildLastOrderFields, findLastOrder } from '~/utils/inventoryLastOrder'

// Stand-in for the i18n `t` function: returns the last part of the key,
// and for the packaging text a readable sentence built from the parameters.
const translate = (key: string, params?: Record<string, unknown>): string => {
  if (key.endsWith('packaging_value') && params) {
    return `1 ${params.orderUnit} = ${params.amount} ${params.baseUnit}`
  }

  return key.split('.').pop() ?? key
}

const buildUnit = (name: string, isBaseUnit: boolean, baseUnitsPerUnit: string): InventoryMaterialUnitSummary => {
  return {
    id: 1,
    unit: { id: 1, name, label: name },
    is_base_unit: isBaseUnit,
    is_stock_unit: false,
    is_order_unit: !isBaseUnit,
    base_units_per_unit: baseUnitsPerUnit,
    display_name: `[${name}]`,
  }
}

const tipBoxUnit = buildUnit('tip box', true, '1.000000')
const cartonUnit = buildUnit('carton', false, '10.000000')
const materialUnits = [tipBoxUnit, cartonUnit]

// Only the fields the functions read are filled in.
const buildOrder = (id: number, orderDate: string, extraFields: object = {}): InventoryOrderListItem => {
  return {
    id,
    order_date: orderDate,
    status: 'ordered',
    status_label: 'Ordered',
    amount: '2.000000',
    order_unit: cartonUnit,
    who_ordered: null,
    project: null,
    notes: null,
    ...extraFields,
  } as unknown as InventoryOrderListItem
}

// Returns the fields as `{ label: value }` so single values are easy to check.
const buildFieldMap = (
  orders: InventoryOrderListItem[],
  units: InventoryMaterialUnitSummary[] = materialUnits,
): Record<string, string> => {
  const fieldMap: Record<string, string> = {}
  for (const field of buildLastOrderFields(orders, units, translate)) {
    fieldMap[field.label] = field.value
  }
  return fieldMap
}

describe('findLastOrder', () => {
  it('returns the order with the latest order date, whatever the list order is', () => {
    const orders = [
      buildOrder(1, '2026-11-01T00:00:00Z'),
      buildOrder(2, '2026-12-01T00:00:00Z'),
      buildOrder(3, '2026-10-01T00:00:00Z'),
    ]

    expect(findLastOrder(orders)?.id).toBe(2)
  })

  it('prefers the larger quantity when orders have the same date', () => {
    const orders = [
      buildOrder(5, '2026-11-20T00:00:00Z', { amount: '1.000000' }),
      buildOrder(4, '2026-11-20T00:00:00Z', { amount: '2.000000' }),
      buildOrder(6, '2026-11-20T00:00:00Z', { amount: '1.000000' }),
    ]

    expect(findLastOrder(orders)?.id).toBe(4)
  })

  it('ignores the time of day: on the same calendar day the larger quantity wins', () => {
    const orders = [
      // Dates without a time zone are read as local time, so both are on the same local day.
      buildOrder(1, '2026-12-16T08:00:00', { amount: '3.000000' }),
      buildOrder(2, '2026-12-16T19:29:43.512', { amount: '1.000000' }),
    ]

    expect(findLastOrder(orders)?.id).toBe(1)
  })

  it('compares same-date quantities in base units when the order units differ', () => {
    const orders = [
      // 1 carton = 10 tip boxes, which is less than 30 tip boxes.
      buildOrder(1, '2026-11-20T00:00:00Z', { amount: '1.000000', order_unit: cartonUnit }),
      buildOrder(2, '2026-11-20T00:00:00Z', { amount: '30.000000', order_unit: tipBoxUnit }),
    ]

    expect(findLastOrder(orders)?.id).toBe(2)
  })

  it('still prefers the later date over a larger quantity', () => {
    const orders = [
      buildOrder(1, '2026-11-20T00:00:00Z', { amount: '9.000000' }),
      buildOrder(2, '2026-12-01T00:00:00Z', { amount: '1.000000' }),
    ]

    expect(findLastOrder(orders)?.id).toBe(2)
  })

  it('prefers the larger id when date and quantity are the same', () => {
    const orders = [buildOrder(5, '2026-12-01T00:00:00Z'), buildOrder(4, '2026-12-01T00:00:00Z')]

    expect(findLastOrder(orders)?.id).toBe(5)
  })

  it('returns null when there are no orders', () => {
    expect(findLastOrder([])).toBeNull()
  })
})

describe('buildLastOrderFields', () => {
  it('returns no fields when there are no orders', () => {
    expect(buildLastOrderFields([], materialUnits, translate)).toEqual([])
  })

  it('shows status, ordered amount and packaging of the latest order', () => {
    const orders = [
      buildOrder(1, '2026-11-01T00:00:00Z', { amount: '7.000000', status_label: 'Product arrived' }),
      buildOrder(2, '2026-12-01T00:00:00Z'),
    ]

    const fieldMap = buildFieldMap(orders)

    expect(fieldMap.status).toBe('Ordered')
    expect(fieldMap.ordered).toBe('2 carton')
    expect(fieldMap.packaging).toBe('1 carton = 10 tip box')
    expect(fieldMap.order_date).toContain('2026')
  })

  it('leaves out who ordered and project when they are empty (orders imported from Excel)', () => {
    const order = buildOrder(1, '2026-12-01T00:00:00Z', { notes: 'Who ordered: AG; Project: Ruef' })

    const labels = buildLastOrderFields([order], materialUnits, translate).map((field) => field.label)

    expect(labels).toEqual(['order_date', 'status', 'ordered', 'packaging'])
  })

  it('shows who ordered and project when they are set', () => {
    const order = buildOrder(1, '2026-12-01T00:00:00Z', {
      who_ordered: { id: 3, username: 'ag', full_name: 'Anna Graf', label: 'Anna Graf' },
      project: { id: 8, name: 'Ruef' },
    })

    const fieldMap = buildFieldMap([order])

    expect(fieldMap.ordered_by).toBe('Anna Graf')
    expect(fieldMap.project).toBe('Ruef')
  })

  it('leaves out packaging when the order unit is the base unit', () => {
    const order = buildOrder(1, '2026-12-01T00:00:00Z', { order_unit: tipBoxUnit })

    const fieldMap = buildFieldMap([order])

    expect(fieldMap.ordered).toBe('2 tip box')
    expect(fieldMap.packaging).toBeUndefined()
  })

  it('leaves out packaging when the base unit of the material is not known', () => {
    const order = buildOrder(1, '2026-12-01T00:00:00Z')

    expect(buildFieldMap([order], []).packaging).toBeUndefined()
  })

  it('leaves out packaging when the factor is not a positive number', () => {
    const order = buildOrder(1, '2026-12-01T00:00:00Z', { order_unit: buildUnit('carton', false, '0.000000') })

    expect(buildFieldMap([order]).packaging).toBeUndefined()
  })

  it('keeps a fractional factor and amount readable', () => {
    const order = buildOrder(1, '2026-12-01T00:00:00Z', {
      amount: '1.500000',
      order_unit: buildUnit('carton', false, '2.500000'),
    })

    const fieldMap = buildFieldMap([order])

    expect(fieldMap.ordered).toBe('1.5 carton')
    expect(fieldMap.packaging).toBe('1 carton = 2.5 tip box')
  })
})
